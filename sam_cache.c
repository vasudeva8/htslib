/*  sam_cache.c -- Functions to create a cache of reads for depth handling

    Copyright (C) 2026 Genome Research Ltd.

    Author: Vasudeva Sarma <vasudeva.sarma@sanger.ac.uk>

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL
THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
DEALINGS IN THE SOFTWARE.  */

#include <assert.h>

#include "sam_cache.h"
#include "htslib/hts_alloc.h"

typedef struct hts_filter_t hts_filter_t;
extern rc_t *get_filter_cache(hts_filter_t *);
extern void set_filter_cache(hts_filter_t *, rc_t *);


#ifdef CACHE_DBG_LOG
FILE *cachelog = NULL;
#endif //CACHE_DBG_LOG

#define CHUNK 1024  //no of items in a cache allocation
#define LIMIT CHUNK * 10000
//joaat
static khint32_t do_hash(khint32_t h, unsigned char *key, khint32_t len, int end) {
    khint32_t i;

    for (i = 0; i < len; ++i) {
        h += key[i];
        h += (h << 10);
        h ^= (h >> 6);
    }

    if (end) {
        h += (h << 3);
        h ^= (h >> 11);
        h += (h << 15);
    }

    return h;
}

int hash_pair(pair_exp p)
{
    khint32_t h = 0;
    h = do_hash(0, &p.mpos, sizeof(p.mpos), 0);
    h = do_hash(h, &p.mtid, sizeof(p.mtid), 0);
    h = do_hash(h, &p.pos, sizeof(p.pos), 0);
    h = do_hash(h, &p.tid, sizeof(p.tid), 0);
    h = do_hash(h, p.qn, strlen(p.qn), 1);
    //no using isize yet
    return h;
}

int cmp_pair(pair_exp l, pair_exp r)
{
    if (l.pos != r.pos)
        return 0;
    else if (l.mpos != r.mpos)
        return 0;
    else if (l.tid != r.tid)
        return 0;
    else if (l.mtid != r.mtid)
        return 0;
    else if (strcmp(l.qn, r.qn))
        return 0;
    else
        return 1;
}

/// @brief ensures depth buffer is big enough
/// @param c pointer to read cache
/// @param sz required size of depth buffer
/// @return 0 on success -ve on failure
static int ensure_depthbuffer(rc_t *c, hts_pos_t sz)
{
    if (c->dp_sz && sz <= c->dp_sz)
        return 0;   //big enough
    int *dpth = hts_realloc_p(c->dpth, sizeof(int), sz);
    if (!dpth)
        return -1;
    c->dpth = dpth;
    c->dp_sz = sz;
    return 0;
}
/// @brief setup read cache
/// @param fp htsFile pointer to which cache to be attached
/// @param wndsz size of cache window
/// @param maxdpth depth limit
/// @return 0 on success and non-zero on failure
int setup_readcache(hts_filter_t *f, int wndsz, int maxdpth)
{
    int i, j, first = 0;
    rc_t *c = NULL;
    ce_t *elem = NULL, *tail = NULL, **p = NULL;
    const int def_wndsz = 3500, def_dpth = 1000;

    c = get_filter_cache(f);
    /*create cache if it doesn't exists. set window and depth size during
    initialisation. when free cache slots are 1, allocate next chunk.*/
    if (!c) { //create cache
        first = 1;
        wndsz = wndsz <= 0 ? def_wndsz : wndsz;
        maxdpth = maxdpth <= 0 ? def_dpth : maxdpth;
        if (!(c = hts_calloc(sizeof(rc_t), 1)))
            goto fail;
        set_filter_cache(f, c);
    } else if (c->cache.f > 1) {    //re-init or retrieval
        //update depth buffer / dpth settings if needed
        if (wndsz || maxdpth) {
            if (wndsz > 0) {        //succeeding window size arg
                //avoid retaining unnecessary buffer if wndsz is less than set
                if (wndsz < c->wndsz) {
                    free(c->dpth);
                    c->dpth = NULL;
                    c->dp_sz = 0;
                }
                if (ensure_depthbuffer(c, wndsz+1))
                    goto fail;
                memset(c->dpth, 0, (wndsz+1) * sizeof(int));
                c->wndsz = wndsz;
            }
            if (maxdpth > 0) {      //succeeding depth arg
                c->maxdpth = maxdpth;
            }
#ifdef CACHE_DBG_LOG
            LG("setup_readcache wnd:%d dpth:%d\n", c->wndsz, c->maxdpth);
#endif //CACHE_DBG_LOG
        }
        return 0;
    }
    //make cache storage
    if (!c->cache.m) {  //initial
        p = hts_calloc_ps(sizeof(ce_t*), c->cache.n, 1);
    } else {            //growing
        p = hts_realloc_ps(c->cache.p, sizeof(ce_t*), c->cache.n, 1);
    }
    if (!p)
        goto fail;
    c->cache.p = p;     //array holding chunks of storage
    //allocate cache elements
    if((elem = hts_calloc(sizeof(ce_t), CHUNK))) {
        c->cache.p[c->cache.n++] = elem;
        if (!c->cache.m) {  //initial
            if (!(elem->r = bam_init1()))
                goto fail;
            c->cache.head = tail = elem;
            i = 1;
#ifdef CACHE_DBG_LOG
            ks_initialize(&elem->log);
#endif //CACHE_DBG_LOG
        } else {            //growing
            tail = c->cache.tail;
            i = 0;
        }
        //initialize and add to tail
        for (; i < CHUNK; ++i) {
            if (!((elem + i )->r = bam_init1()))
                goto fail;
            tail->next = elem + i;
            tail = tail->next;
#ifdef CACHE_DBG_LOG
            ks_initialize(&elem->log);
#endif //CACHE_DBG_LOG
        }
        c->cache.m += CHUNK;
        c->cache.f += CHUNK;
        c->cache.tail = tail;
    } else
        goto fail;

    if (first) {    //setup starting params
        c->w_st = c->w_en = c->w_en_old = -1;
        c->tid = -2;
        c->umap_st = 0;
        if (!c->selpair && !(c->selpair = kh_init(pair)))
            goto fail;

        if (!c->hash_nsel && !(c->hash_nsel = kh_init(dischash)))
            goto fail;

        //todo check the +1 allocations
        if (wndsz) {    //window size arg in use
            if (ensure_depthbuffer(c, wndsz+1))
                goto fail;
            memset(c->dpth, 0, (wndsz+1) * sizeof(int));
            c->wndsz = wndsz;
        }
        if (maxdpth) {  //depth arg in use
            c->maxdpth = maxdpth;
        }
#ifdef CACHE_DBG_LOG
        LG("setup_readcache wnd:%d dpth:%d\n", c->wndsz, c->maxdpth);
#endif //CACHE_DBG_LOG
    }

    return 0;

fail:
    if (c) {
        for (i = 0; i < c->cache.n; ++i) {
            elem = c->cache.p[i];
            for (j = 0; j < CHUNK; ++j) {
                bam_destroy1(elem[j].r);
#ifdef CACHE_DBG_LOG
                ks_free(&(elem[j].log));
#endif //CACHE_DBG_LOG
            }
            free(elem);
            c->cache.p[i] = NULL;
        }
        free(c->cache.p);
        c->cache.p = NULL;
        free(c->dpth);
        c->dpth = NULL;
        free(c);
        set_filter_cache(f, NULL);
    }
    hts_log_warning("Failed to setup readcache");
    return 1;
}

/// @brief destroys the read cache
/// @param fp htsFile pointer
void destroy_readcache(hts_filter_t *f)
{
    int i, j;
    ce_t *elem = NULL;
    rc_t *c = get_filter_cache(f);
    khint_t iter;

    if(!c)      //cache not in use
        return;

    for (iter = kh_begin(c->selpair); iter != kh_end(c->selpair); ++iter) {
        if (kh_exist(c->selpair, iter)) {
            const char *ky = kh_key(c->selpair, iter);
            kh_del(pair, c->selpair, iter);
            free(ky);
        }
    }

    for (iter = kh_begin(c->hash_nsel); iter != kh_end(c->hash_nsel); ++iter) {
        if (kh_exist(c->hash_nsel, iter)) {
            pair_exp ky = kh_key(c->hash_nsel, iter);
            kh_del(dischash, c->hash_nsel, iter);
            free(ky.qn);
        }
    }

    while (c->head) {   //clear remaining reads
        elem = c->head->next;
        LGlog(&c->head->log, "%s", "cleanup");
        ret_cache(c, c->head, 0);
        c->head = elem;
    }
    while (c->head_nsel) {  //clear non-selected reads
        elem = c->head_nsel->next;
        LGlog(&c->head_nsel->log, "%s", "cleanup");
        ret_cache(c, c->head_nsel, 0);
        c->head_nsel = elem;
    }
    //cleanup cache
    for (i = 0; i < c->cache.n; ++i) {
        elem = c->cache.p[i];
        for (j = 0; j < CHUNK; ++j) {
            bam_destroy1(elem[j].r);
#ifdef CACHE_DBG_LOG
            ks_free(&elem[j].log);
#endif //CACHE_DBG_LOG
        }
        free(elem);
    }
    free(c->cache.p);
    free(c->dpth);
    kh_destroy(pair, c->selpair);
    free(c);
    set_filter_cache(f, NULL);
}

//implementation / internals
/// @brief marks the access as thr' iterator
/// @param fp htsFile pointer
void set_iter_access(htsFile *fp) {
    /*when cache is used thr' iterator, cached read handling is done in itr_nxt
      when it is used on whole file, it is done in sam_read1. this flag
      helps to identify these scenarios and use cache appropriately*/
    rc_t *c = get_filter_cache(fp->filter);
    if (c) {    //cache is in use
        c->itr = 1;
    }
}
/// @brief retrieves the how the cache is accessed, thr' iterator/for whole file
/// or not in use at all
/// @param fp htsFile pointer for cache access
/// @return 1 if thr' iterator and 0 if not in use / not thr' iterator
int get_iter_access(htsFile *fp) {
    rc_t *c = get_filter_cache(fp->filter);
    if (c) {    //cache in use
        return c->itr;
    }
    return 0;       //cache not in use
}
/// @brief cache's status
/// @param c read cache
/// @return cache status enum showing status of cache
cs get_readcache_status(rc_t *c) {
    return c ? c->sts : NOTREADY;
}

//todo htsopt3 to try
//-1 on failure and 1 when required and 0 on skip
/// @brief update the depth buffer based on reads length
/// @param c read cache
/// @param e cache element holding the read under processing
/// @return -ve - error, 0 - success
static int update_depth(rc_t *c, ce_t *e)
{
    //TODO may be add prfetch here? or on parent?
    int *dpth = NULL;
    uint32_t *cgr = bam_get_cigar(e->r), i, j;
    int clen, off;
    hts_pos_t st, en, len = 0, h;
    if (!c->dpth) {     //setup depth buffer
        if (ensure_depthbuffer(c, c->dp_sz + 1))
            goto fail;
        c->dp_en = c->w_st + c->dp_sz;
        off = 0;
    }
    st = c->w_st; en = c->dp_en;
    if (st > e->pos)
        goto fail;  //not sorted?
    if (st < e->pos) {
        off = e->pos - st;
        len = off + e->len;
    } else {
        off = st - e->pos;
        len = e->len - off;
        off *= -1;
    }
    if (en < (c->w_st+len)) {   //goes over the end of buffer, increase it
        len = c->w_st + len - en;
        hts_pos_t bkpsz = c->dp_sz;
        if (ensure_depthbuffer(c, len + c->dp_sz))
            goto fail;
        memset(c->dpth + bkpsz, 0, len * sizeof(int));
        c->dp_en = en = c->w_st + c->dp_sz;
    }
    len = 0;
    dpth = c->dpth;
    for (i = 0; i < e->r->core.n_cigar; ++i) {
        if (!(bam_cigar_type(bam_cigar_op(cgr[i])) & 2)) {   //not consuming ref
            continue;
        }
        clen = bam_cigar_oplen(cgr[i]);
        //inc buffer is an attempt to force compiler to use intrinsics
        for (j = 0; j < clen; ++j) {
            ++dpth[off + len + j];
        }
        len += clen;
    }
    return 0;

fail:
    return -1;
}
/// @brief return the storage back to cache
/// @param c read cache
/// @param elem element/space in cache
void ret_cache(rc_t *c, ce_t* elem, int force)
{
    if ((elem->flag & BAM_FPAIRED) && !(elem->flag & BAM_FUNMAP)) {
        if (elem->mpos <= c->w_en_old || force) {    //not required for next windows either
            //paired and mate mapped, remove from expected pair
            LG("retcache %"PRIu64"\n", elem->ord);
            khiter_t it = kh_get(pair, c->selpair, bam_get_qname(elem->r));
            if (it != kh_end(c->selpair) && kh_exist(c->selpair, it)) {
                const char *ky = kh_key(c->selpair, it);
                kh_del(pair, c->selpair, it);
                free(ky);
                LG("remoed from selpair %"PRIu64"\n", elem->ord);
            }
        } //else let it continue until its pair is found?
    }
#ifdef CACHE_DBG_LOG
    if (elem->ord) {
        LG("LG ret %"PRIu64" %s\n", elem->ord, elem->log.l?elem->log.s:"");
    }
    ks_clear(&elem->log);
#endif //CACHE_DBG_LOG
    //add as head in cache
    elem->prev = NULL;
    elem->ord = 0;
    elem->len = 0;
    elem->next = c->cache.head;
    c->cache.head->prev = elem;
    c->cache.head = elem;
    ++c->cache.f;
}

/// @brief get cache element / storage from preallocated cache
/// @param fp htsFile pointer to setup / retrieve cache
/// @return ce_t* on success or NULL on failure
ce_t* get_cache(htsFile *fp)
{
    rc_t *c = get_filter_cache(fp->filter);
    ce_t *ret = NULL;

    //create enough space
    if (setup_readcache(fp->filter, 0, 0))   //passing 0 to avoid re-initialization
        goto fail;

    ret = c->cache.head;
    c->cache.head = c->cache.head->next;
    c->cache.head->prev = NULL;
    ret->prev = NULL;
    ret->next = NULL;
    --c->cache.f;
    return ret;
fail:
    return NULL;
}
/// @brief mark end of input
/// @param p read cache pointer
/// @param e allocated and unused space
void notify_end(void *p, void *e)
{
    rc_t *c = (rc_t*)p;
    c->sts = END;   //end
    c->tid = -3;    //reset that it doesn't match to any/initial vals
    //real end of input, unlike iterator where it could be just end of a region
    ret_cache(c, (ce_t*)e, 0);
}

/// @brief add a read to cache
/// @param c pointer to read cache
/// @param e cache element containing the read to be cached
/// @param sts to return status of cache post caching
/// @return -1 on failure 0 on success
int addto_readcache(rc_t *c, ce_t *e, cs *sts)
{
    int unmap = 0;

    e->ord = ++(c->ord);
    //copy relevant ones for perf.
    e->flag = e->r->core.flag;
    e->mpos = e->r->core.mpos;
    e->mtid = e->r->core.mtid;
    e->pos  = e->r->core.pos;
    e->tid  = e->r->core.tid;
    e->isize = e->r->core.isize;
    if (!(e->flag & BAM_FUNMAP)) {
        if (c->w_st == -1) {
            //starting, use pos of 1st or one being added as start of window
            c->w_st = c->head ? c->head->pos : e->pos;
            c->w_en_old = -1;
            c->w_en = c->w_st + c->wndsz;   //end of wnd
            c->dp_en = c->w_st + c->dp_sz;  //end of depth buffer
        }
        e->len = bam_cigar2rlen(e->r->core.n_cigar, bam_get_cigar(e->r));
    } else {
        unmap = 1;  //unmapped, add w/o depth check
        if (!c->umap_st) {
            c->umap_st = c->ord;
        }
        e->len = 0;
    }
    LG("+ %s %"PRIu64"\t\t%"PRIhts_pos" %"PRIhts_pos" %"PRIhts_pos" %"PRIhts_pos" %"PRIhts_pos"\n", bam_get_qname(e->r), e->ord, c->w_st, e->pos, e->len, e->pos + e->len - 1, c->w_en);
    if (!c->head) {
        c->head = c->tail = e;
    } else {
        ce_t *p = c->tail;
        ce_t *tmpn = NULL;
        //add to the tail
        if (!unmap) {
            if (p->tid > e->tid || (p->tid == e->tid && p->pos > e->pos) || (p->tid == -1)) {
                hts_log_error("Unsorted data");
                return -1;   //not sorted!
            }
        }
        if (p) {    //useful if read is sorted based on len and being inserted
            tmpn = p->next;
            p->next = e;
            e->prev = p;
            e->next = tmpn;
            if (tmpn)
                tmpn->prev = e;
            if (p == c->tail)
                c->tail = e;
        } else { //either last or 1st
            if (c->head == c->tail && !c->tail) {   //none in list
                c->tail = c->head = e;
                e->prev = e->next = NULL;
            } else {    //insert 1st
                tmpn = c->head;
                c->head = e;
                e->prev = NULL;
                e->next = tmpn;
                if(tmpn)
                    tmpn->prev = e;
            }
        }
    }
    //todo do we need a limit on max no of items that are cached? like the whole file is for same pos, probably cant be loaded!
    if (c->tid == e->tid) {
        if (c->w_en < e->pos) {  //post window, process and advance
            LG("wnd full\n");
            c->sts = WNDFULL;   //wnd full, go for processing
        } else {
            c->sts = CACHING;   //caching
            if (unmap && c->ord - c->umap_st > LIMIT) {
                c->sts = WNDFULL;
                c->umap_st = 0;
                LG("wnd full - LIMIT\n");
            }
        }
    } else if (c->tid != -2) {
        LG("tid change\n");
        c->sts = READY;        //ready for processing TODO cached
    } else {
        c->sts = CACHING;       //caching
    }

    c->tid = e->tid;
    if (sts)
        *sts = c->sts;
    LGlog(&e->log, "%s,%"PRIu64",added,%d,%d,%"PRIhts_pos",%"PRIhts_pos",%"PRIu64",%"PRIhts_pos",", bam_get_qname(e->r), e->ord,e->tid, e->flag,e->pos, e->mpos,e->len, e->len+e->pos);
    return 0;
}

/// @brief get read from processed cache
/// @param c pointer to read cache
/// @param b pointer to bam data, to which read data is copied
/// @param end end of read, for iterators
/// @return -1 on failure, 0 when nothing to retrieve and 1 with read retrieved
int getfrom_readcache(rc_t *c, bam1_t *b, hts_pos_t *end)
{
    if (!c || c->sts < READY) {    //not ready!
        return 0;
    }
    //todo at some point, removal from selpair need to be done based on pos as well
    uint64_t sel = UINT64_MAX, ins = UINT64_MAX;
    ce_t *e = c->head_sel, *f = c->head_ins, *p = NULL;

    //get from selected or inserted list, based on ordinal
    if (e)
        sel = e->ord;
    if (f)
        ins = f->ord;
    if(sel < ins)
        p = e;
    else {
        p = f;
    }
    if (p && (c->sts == READY || c->sts == END)) {
        //send only upto start of wnd to maintain the order, except when it is end
        if (!bam_copy1(b, p->r))
            return -1;
        if (p == e) {   //remove from sel list
            c->head_sel = p->next;
            if (!c->head_sel) {
                c->tail_sel = NULL;
                c->last_sel = NULL;
            }
        } else {        //remove from ins list
            c->head_ins = p->next;
            if (!c->head_ins) {
                c->tail_ins = NULL;
                c->last_ins = NULL;
            }
        }
        if (!c->head_sel && !c->head_ins && c->sts != END) {
            c->sts = NOTREADY;    //not ready
        } else {
            if (c->head_sel) hts_prefetch(c->head_sel);
            if (c->head_ins) hts_prefetch(c->head_ins);
        }
        LG("- %s %"PRIu64"\n", bam_get_qname(b), p->ord);
        LGlog(&p->log, "%s", ",retrieved");
        if (end) *end = p->len + p->pos;
        ret_cache(c, p, 0); //return storage to cache
        return 1;
    }
    return 0;
}
/// @brief find a read matching to given one from non-selected list
/// @param c pointer to read cache
/// @param e pointer to read for which pair need to be found
/// @param pp pointer to previous one of the pair, to maintain list
/// @return NULL when not found and cache element pointer when found
static inline ce_t* find_nsel(rc_t *c, ce_t *e, ce_t **pp)
{
    /*ce_t *s = c->head_nsel;
    *pp = NULL;
    while (s) {
        if (s->next)
            hts_prefetch(s->next);
        if (s->ord > e->ord)
            break;  //not found
        if (s->pos == e->mpos &&
            s->mpos == e->pos &&
            s->tid == e->mtid &&
            s->mtid == e->tid &&
            !strcmp(bam_get_qname(s->r), bam_get_qname(e->r)))
            return s;   //found
        *pp = s;
        s = s->next;
    }*/
    ce_t *s = NULL, *prev = NULL;
    pair_exp ky;
    *pp = NULL;

    ky.mpos = e->pos;
    ky.mtid = e->tid;
    ky.pos = e->mpos;
    ky.tid = e->mtid;
    ky.qn = bam_get_qname(e->r);

    LG("checking for pair of %lld %s\n", e->ord, e->r->data);
    khiter_t it = kh_get(dischash, c->hash_nsel, ky);
    if (it != kh_end(c->hash_nsel) && kh_exist(c->hash_nsel, it)) {
        s = kh_val(c->hash_nsel, it);
        while (s) {
            LG("checking %lld...", s->ord);
            if (s->pos == e->mpos &&
                s->mpos == e->pos &&
                s->tid == e->mtid &&
                s->mtid == e->tid &&
                s->isize == -1 * e->isize &&
                !strcmp(bam_get_qname(s->r), ky.qn)) {
                    LG("found pair as %lld %s\n", s->ord, s->r->data);
                if (s->next) {  //remove from list and set rest in val.
                    if (s->prev) {
                        LG("updating chain...%lld->%lld", s->prev->ord, s->next->ord);
                        s->prev->next = s->next;
                        s->next->prev = s->prev;
                    } else {
                        LG("updating head %lld->", s->next->ord);
                        kh_val(c->hash_nsel, it) = s->next;
                        s->next->prev = NULL;
                    }
                    s->next = NULL;
                } else {        //last one!
                    if (s->prev) {
                        LG("updating chain %lld->NULL", s->prev->ord);
                        s->prev->next = NULL;
                    } else {    //remove n delete key
                        LG("removing n del %lld", s->ord);
                        kh_del(dischash, c->hash_nsel, it);
                        free(kh_key(c->hash_nsel, it).qn);
                    }
                }
                LG("\n");
                return s;
            } else {
                s = s->next;
            }
        }
    }
    return NULL;
}
/// @brief move the read/cache element from main list to selected/unselected/insert list
/// @param c pointer to cache
/// @param ep pointer to previous element to maintain the list
/// @param e element being moved
/// @param en next element
/// @param sel 1 to move read to selected list 0 to move to nselected list
/// @param ins 1 to move to insert list, relevant with sel = 1
static inline int move_read(rc_t *c, ce_t *ep, ce_t *e, ce_t* en, int sel, int ins)
{
    int paired = (e->flag & BAM_FPAIRED) &&
        !(e->flag & BAM_FUNMAP) && !(e->flag & BAM_FMUNMAP) &&
        (e->mtid != -1) && (e->mpos != -1);
    if (!ins) {     //remove from cache
        if (en)
            en->prev = ep;
        if (c->head == e)
            c->head = en;
        if (c->tail == e)
            c->tail = ep;
        if (!c->head)
            c->tail = c->head;
        if(ep) {
            ep->next = en;
        }
    } else {        //remove from nsel
        if (ep) {
            ep->next = en;
        } else {
            c->head_nsel = en;
        }
        if (en)
            en->prev = ep;
        else
            c->tail_nsel = ep ? ep : NULL;

    }
    e->next = NULL;
    e->prev = NULL;

    if (sel) {      //moving to sel/ins list
        //insert in required pos, starting from tail, in order of ordinal
        ce_t *s = ins? c->tail_ins : c->tail_sel, *p = NULL;
        if (s && s->ord < e->ord) { //shortcut
            s->next = e;
            e->next = NULL;
            e->prev = s;
            if(ins) {
                c->tail_ins = e;
                c->last_ins = e;
            } else {
                c->tail_sel = e;
                c->last_sel = e;
            }
            return 0;
        }
        //find proper place
        s = ins?
                (c->last_ins && e->pos == c->last_ins->pos && e->ord < c->last_ins->ord) ? c->last_ins : c->tail_ins :
                (c->last_sel && e->pos == c->last_sel->pos && e->ord < c->last_sel->ord) ? c->last_sel : c->tail_sel;
        while (s) {
            if (s->ord < e->ord) {  //add in ascending order
                break;
            }
            s = s->prev;
        }
        if (!s) {   //as head
            if (ins) {
                p = c->head_ins;
                c->head_ins = e;
                c->last_ins = e;
            }
            else {
                p = c->head_sel;
                c->head_sel = e;
                c->last_sel = e;
            }
            e->prev = NULL;
            e->next = p;
            if(p)
                p->prev = e;
            else {  //update tail
                if (ins) {
                    c->tail_ins = e;
                } else {
                    c->tail_sel = e;
                }
            }
        } else {
            p = s->next;
            s->next = e;
            e->prev = s;
            e->next = p;
            if (p)
                p->prev = e;
            if (ins) {
                c->last_ins = e;
            } else {
                c->last_sel = e;
            }
        }
        return 0;
    } else if (paired) {
        pair_exp ky;
        khiter_t it;
        int ret = 0;
        ky.mpos = e->mpos;
        ky.mtid = e->mtid;
        ky.pos = e->pos;
        ky.tid = e->tid;
        if (!(ky.qn = strdup(bam_get_qname(e->r))))
            return -1;
        it = kh_put(dischash, c->hash_nsel, ky, &ret);
        if (ret < 0) {      //failed
            free(ky.qn);
            return -1;
        } else if (!ret) {  //exist, queue it
            ce_t *v = kh_val(c->hash_nsel, it);
            if (v) {
                e->next = v;
                v->prev = e;
                e->prev = NULL;
                LG("queueing %lld->%lld\n", e->ord, v->ord);
            }
            kh_val(c->hash_nsel, it) = e;
        } else {            //add
            kh_val(c->hash_nsel, it) = e;
            LG("queueing %lld\n", e->ord);
        }
        LG("added %s to hash; it %d ret %d\n", ky.qn, it, ret);
        return 0;
    } else { //non selected, non paired reads, release them
        LGlog(&e->log, "%s", "npair,disc");
        if(ep)
            ep->next = en;
        if (en)
            en->prev = ep;
        ret_cache(c, e, 0);
        return 0;
    }
}

void cleanup_pairhash(rc_t *c, int clearall)
{
    khiter_t it;
    pair_exp* p = NULL;
    LG("cleanuppairhash all %d\n", clearall);
    for (it = kh_begin(c->selpair); it != kh_end(c->selpair); ++it) {
        if (kh_exist(c->selpair, it)) {
            p = &kh_val(c->selpair, it);
            if (p->mpos < c->w_en || clearall) {    //no need to keep anymore
                const char *ky = kh_key(c->selpair, it);
                kh_del(pair, c->selpair, it);
                free(ky);
                LG("retcache with pos %"PRIu64"\n", p->mpos);
            }
        }
    }
}

void cleanup_nselhash(rc_t *c)
{
    khiter_t it;
    pair_exp *ky = NULL;
    ce_t *v = NULL, *vn = NULL;
    LG("cleanupnselhash\n");
    for (it = kh_begin(c->hash_nsel); it != kh_end(c->hash_nsel); ++it) {
        if (kh_exist(c->hash_nsel, it)) {
            ky = &kh_key(c->hash_nsel, it);
            v = kh_val(c->hash_nsel, it);
            while (v) {
                vn = v->next;
                ret_cache(c, v, 1);
                v = vn;
            }
            LG("cleared %s in hash; it %d\n", ky->qn, ky);
            free(ky->qn);
            kh_del(pair, c->hash_nsel, it);
        }
    }
}

/// @brief reset cache status, for next tid/iterator...
/// @param c pointer to read cache
static inline void reset_depth(rc_t* c)
{
    c->w_st = -1;
    if (c->dp_sz <= 0 || !c->dpth)
        return;
    memset(c->dpth, 0, c->dp_sz * sizeof(int));

    ce_t *en = NULL;
    //clear all from previous tid
    while (c->head && c->head->tid != c->tid) {
        en = c->head->next;
        LGlog(&c->head->log, "%s", "h-reset");
        ret_cache(c, c->head, 0);
        c->head = en;
    }
    if (!c->head) c->tail = NULL;
    else c->head->prev = NULL;

    //clear whole non selected ones
    cleanup_nselhash(c);
    while (c->head_nsel) {
        en = c->head_nsel->next;
        LGlog(&c->head_nsel->log, "%s", "n-reset");
        ret_cache(c, c->head_nsel, 0);
        c->head_nsel = en;
    }

    c->tail_nsel = NULL;
    cleanup_pairhash(c, 1);
}
/// @brief process the cached reads and find required ones
/// @param c read cache
/// @return 0 on success and -ve on error
int process_readcache(rc_t *c)
{
    ce_t *e = NULL, *ep = NULL, *en = NULL;
    hts_pos_t pos, off;
    khiter_t pairitr;
    char *name = NULL;
    if (!c->head)
        return 0;

    hts_pos_t endpos = c->w_en < c->tail->pos ? c->tail->pos - 1 : c->w_en;
    hts_pos_t lastpos = 0;

    if(c->sts == END) {
        //fine tune endpos for last iteration, by looking for valid len which may not be the tail one!
        e = c->head;
        lastpos = c->head->pos + c->head->len;
        while (e) {
            pos = e->pos + e->len;
            if (lastpos < pos)
                lastpos = pos;
            e = e->next;
        }
        if (endpos < lastpos) {
            endpos =  lastpos - 1;
        }
    }
    pos = c->w_st;
    while (pos <= endpos) {
        if (!(e = c->head))
            break;
        if (e->r->core.pos > pos && e->r->core.tid != c->tid) { //shortcut to nxt pos
            pos = e->r->core.pos;
        }
        ep = NULL;
        //discard any irrelevant ones
        while (e && (e->pos <= pos) && ((c->tid != e->tid) || c->sts == WNDFULL)) {
            en = e->next;
            if (e->flag & BAM_FUNMAP) { //unmapped, nothing further to check
                LGlog(&e->log, "%s%"PRIhts_pos, "sel-unmapped,", pos);
                LG("* x %"PRIhts_pos" selunmapped\n", e->ord);
                move_read(c, ep, e, en, 1, 0);  //ignore result as it never fails on selection
            } else if (e->pos + e->len - 1 < pos) {
                //not relevant for this pos or succeeding ones
                //check whether pair is selected before discarding
                pairitr = kh_get(pair, c->selpair, bam_get_qname(e->r));
                if (pairitr != kh_end(c->selpair)) {
                    pair_exp *p = &kh_val(c->selpair, pairitr);
                    if (p->mpos == e->pos &&
                        p->mtid == e->tid &&
                        p->pos == e->mpos &&
                        p->tid == e->mtid &&
                        p->isize == -1 * e->isize) {   //pair already selected
                        const char *ky = kh_key(c->selpair, pairitr);
                        kh_del(pair, c->selpair, pairitr);    //remove from expected pairs
                        free(ky);
                        LGlog(&e->log, "%s%"PRIhts_pos, "sel as paired,", pos);
                        move_read(c, ep, e, en, 1, 0);   //select, ignore result
                        LG("* x %"PRIhts_pos" selpaired\n", e->ord);
                        //no depth update!
                    } else {
                        LGlog(&e->log, "%s%"PRIhts_pos, "nsel,", pos);
                        if (move_read(c, ep, e, en, 0, 0) < 0) {   //move to unselected
                            LG("* x %"PRIhts_pos" nsel failed\n", e->ord);
                            return -1;
                        }
                        LG("* x %"PRIhts_pos" nsel\n", e->ord);
                    }
                } else {
                    LGlog(&e->log, "%s%"PRIhts_pos",", "nsel,", pos);
                    LG("* x %"PRIhts_pos" nsel2\n", e->ord);
                    if (move_read(c, ep, e, en, 0, 0) < 0) {   //move to unselected
                        LG("* x %"PRIhts_pos" nsel2 failed\n", e->ord);
                        return -1;
                    }
                }
            } else {
                ep = e;
            }
            e = en;
        }
        //e = c->head;
        //ep = NULL;
        off = pos - c->w_st;
        if (c->head == c->tail && c->sts == WNDFULL) {
            //lastone --> all from wnd are done and last one to be considered in nxt iteration
            //endpos = pos;
            break;
        } else {
            if (c->dp_sz <= off) {
                hts_pos_t bkp = c->dp_sz, ln = 100;
                if (ensure_depthbuffer(c, c->dp_sz + ln)) {
                    goto fail;
                }
                memset(c->dpth + bkp, 0, ln * sizeof(int));
                c->dp_en += ln;
            }
        }
        //select the last one covering the pos
        en = e;
        e = ep;
        while (c->dpth[off] < c->maxdpth && e) { //have enough depth
            ep = e->prev;
            LG("* x %"PRIhts_pos" sel @ %"PRIhts_pos"\n", e->ord, pos);
            LGlog(&e->log, "%s%"PRIhts_pos, "sel,", pos);
            move_read(c, ep, e, en, 1, 0);  //ignore return
            if (update_depth(c, e) < 0) {
                goto fail;
            }
            //get/set for pair
            if (e->flag & BAM_FPAIRED && !(e->flag & BAM_FMUNMAP)) {
                int sel = 0, search = 0, add = 0;
                if (e->mpos > pos) {  //upcoming mate, add to hash
                    add = 1;
                    LG("%s added to selpair\n", bam_get_qname(e->r));
                } else {                //started early or same pos, still under processing?
                    pairitr = kh_get(pair, c->selpair, bam_get_qname(e->r));
                    if (pairitr != kh_end(c->selpair)) {
                        pair_exp *p = &kh_val(c->selpair, pairitr);
                        if (p->mpos == e->pos &&
                            p->mtid == e->tid &&
                            p->pos == e->mpos &&
                            p->tid == e->mtid &&
                            p->isize == -1 * e->isize) {   //pair already selected
                            sel = 1;
                            LG("%s pair found from selpair\n", bam_get_qname(e->r));
                        } else {
                            LG("%s not matching in selpair\n", bam_get_qname(e->r));
                            search = 1;
                        }
                    } else {    //pair not selected or still under processing
                        search = 1;
                    }
                }
                if (search) {
                    ce_t *o = NULL, *op = NULL;
                    if ((o = find_nsel(c, e, &op))) {
                        LGlog(&o->log, "%s%"PRIhts_pos",%"PRIhts_pos",", "sel from nsel as paired ", e->ord, pos);
                        move_read(c, op, o, o->next, 1, 1);   //select, ignore return
                        //no depth update!
                    } else {//not found
                        add = 1;    //still under processing?
                        LG("no pair found in non selected, %"PRIu64"\n", e->ord);
                    }
                }
                if (add) {
                    int r = -1;
                    if (!(name = strdup(bam_get_qname(e->r))))
                        goto fail;
                    pairitr = kh_put(pair, c->selpair, name, &r);
                    if (r == -1)
                        goto fail;
                    pair_exp *p = &kh_val(c->selpair, pairitr);
                    p->pos = e->pos; p->tid = e->tid;
                    p->mpos = e->mpos; p->mtid = e->mtid; p->isize = e->isize;
                    name = NULL;
                }
                if (sel && pairitr != kh_end(c->selpair)) {    //remove from hash
                    const char *ky = kh_key(c->selpair, pairitr);
                    kh_del(pair, c->selpair, pairitr);
                    free(ky);
                }
            }
            e = ep;
            if (e)
                hts_prefetch(e->r);
        }
        ++pos;
        continue;
    }
    //assert((c->head && c->tail) || (c->sts != WNDFULL));
    //check for any pairs discarded due to sufficient depth and select
    LG("pos at lpexit %"PRIhts_pos", head %llu\n", pos, c->head?c->head->ord:0);
    e = c->head;
    ep = NULL;
    if (c->head && !(c->head == c->tail && c->sts == WNDFULL))
        --pos;  //out of loop --> ++pos
    while (e && (e->pos <= pos) && ((c->tid != e->tid) || c->sts == WNDFULL)) {
        en = e->next;
        if (!(e->flag & BAM_FPAIRED) || e->flag & BAM_FMUNMAP) {    //no need to check for pair
            ep = e;
            e = en;
            continue;
        } //TODO check the overlapping ones get selected by this or not.
        pairitr = kh_get(pair, c->selpair, bam_get_qname(e->r));
        if (pairitr != kh_end(c->selpair)) {
            pair_exp *p = &kh_val(c->selpair, pairitr);
            if (p->mpos == e->pos &&
                p->mtid == e->tid &&
                p->pos == e->mpos &&
                p->tid == e->mtid) {   //pair already selected
                const char *ky = kh_key(c->selpair, pairitr);
                kh_del(pair, c->selpair, pairitr);    //remove from expected pairs
                free(ky);
                LGlog(&e->log, "%s%"PRIhts_pos, "sel as pair on wnd move,", pos);
                move_read(c, ep, e, en, 1, 0);   //select, ignore return
                //no depth update!
            } else {
                ep = e;
            }
        } else {
            ep = e;
        }
        e = en;
    }
    if (c->sts != WNDFULL) { //when it is not wnd full, tid change or end
        reset_depth(c);
    } else {    //update window
        en = NULL;
        hts_pos_t adj = c->tail ? c->tail->pos - c->w_en : 0; //last one, out of window - current end todo ajdust w_en with a -1 to ahve wnd like [] instaed of [) and see how adj needs update
        hts_pos_t new_st = c->w_st + adj;
        hts_pos_t bkp_st = c->w_st;
        uint64_t last = c->tail_sel ? c->tail_sel->ord : 0;
        uint64_t lasti = c->tail_ins ? c->tail_ins->ord : 0;
        if (lasti > last)
            last = lasti;
        int rem = 0;
        cleanup_nselhash(c);
        if (c->head_nsel) {
            while ( c->head_nsel->pos + c->head_nsel->len - 1 < new_st || c->head_nsel->ord < last) {
                rem = 1;
                en = c->head_nsel->next;
                LG("* nsel discarded %s %"PRIu64"\n", bam_get_qname(c->head_nsel->r), c->head_nsel->ord);
                LGlog(&c->head_nsel->log,"%s","nsel-disc");
                ret_cache(c, c->head_nsel, 0);
                if(!(c->head_nsel = en)) {
                    c->tail_nsel = NULL;
                    break;
                } else {
                    c->head_nsel->prev = NULL;
                }
            }
        }
        //TODO: note: is the pos check redundant? more on ordinal check; on new tid, head is there and new_st is not relevant
        if (c->head) {//////
            while ( c->head->pos + c->head->len - 1 < new_st || c->head->ord < last) {
                rem = 1;
                en = c->head->next;
                LG("* discarded %s %"PRIu64" last %"PRIu64" new_st %"PRIhts_pos"\n", bam_get_qname(c->head->r), c->head->ord, last, new_st);
                LGlog(&c->head->log,"%s,%"PRIhts_pos",%s", "wndchange", pos,"disc");
                ret_cache(c, c->head, 0);
                if(!(c->head = en)) {
                    c->tail = NULL;
                    break;
                } else {
                    c->head->prev = NULL;
                }
            }
        }
        if (rem) {
          LG("* wnd full, removed items from head_nsel\n");
        }
        else {
           LG("* wnd full, 0 removed items from head_nsel, [%"PRIhts_pos"-%"PRIhts_pos"] %"PRIhts_pos"\n", c->w_st, c->w_en, c->head_nsel?c->head_nsel->pos : 0);
        }
        cleanup_pairhash(c, 0);
        c->w_st = c->head ? c->head->pos : new_st;    //move wnd
        c->w_en_old = c->w_en;
        c->w_en = c->w_st + c->wndsz;
        adj = c->w_st - bkp_st;
        if (adj >= c->dp_sz) {
            memset(c->dpth, 0, c->dp_sz * sizeof(int));
            c->dp_en = c->w_st + c->dp_sz;
        } else {
            LG("adj %"PRIhts_pos", mv %"PRIhts_pos"-%"PRIhts_pos",", adj, c->w_st+adj, c->w_st+c->dp_sz);
            LG("0 set %"PRIhts_pos" - %"PRIhts_pos"\n", c->w_st+c->dp_sz-adj,c->w_st+c->dp_sz);
            memmove(c->dpth, c->dpth + adj, (c->dp_sz - adj) * sizeof(int));
            memset(c->dpth + c->dp_sz - adj, 0, adj * sizeof(int));
            c->dp_en += adj;
        }
        c->sts = READY;    //reset full status n get already processed
    }
    LG("x new wnd: %"PRIhts_pos" - %"PRIhts_pos" dp_en %"PRIhts_pos", dsz %d, sts %d\n", c->w_st, c->w_en, c->dp_en, c->dp_sz, c->sts);

    return 0;
fail:
    if (name)
        free(name);
    return -1;
}
/// @brief retrieves bam pointer from cache storage
/// @param p cache storage retrieved
/// @return bam pointer as void *
bam1_t *get_readbuffer(ce_t *e)
{
    return e->r;
}

//wrappers for iterators
//these wrappers help to avoid complexity in hts / iterator code by moving the
//cache structure access to this file

/// @brief get read cache
/// @param itr iterator which is in use
/// @param data custom data with iterator (htsFile/kstring based on invoker)
/// @return read cache pointer
void* get_sam_readcache(hts_itr_t *itr, void *data)
{
    hts_filter_t *f = NULL;
    /*invoked from itr_nxt, which is used by utilities like tabix as well.
    cache is in use only for sam data and to identify the invocation usecache
    flag is used. this flag is set when iterator is used in sam context.*/
    if (itr && itr->usecache)
        f = ((htsFile*)data)->filter;
    return get_filter_cache(f);
}
/// @brief wrapper to get read from cache
/// @param p read cache pointer
/// @param s bam storage for output
/// @param tid tid of output read
/// @param beg beg of output read
/// @param end end of output read
/// @return -1 on failure, 0 when nothing to retrieve and 1 with read retrieved
int getfrom_readcache_iter(void *p, void *s, int *tid, hts_pos_t *beg, hts_pos_t* end)
{
    rc_t *c = (rc_t*)p;
    bam1_t *b = (bam1_t*)s;
    int ret = getfrom_readcache(c, b, end);
    if (ret > 0) {
        *tid = b->core.tid;
        *beg = b->core.pos;
    }
    return ret;
}
/// @brief wrapper to get cache storage
/// @param data custom data for iterator, htsfile pointer for sam data
/// @return storage released from cache or NULL
void *get_cache_iter(void *data)
{
    htsFile *fp = (htsFile*)data;
    void *p = get_cache(fp);
    return p;
}
/// @brief retrieves bam pointer from cache storage
/// @param p cache storage retrieved
/// @return bam pointer as void *
void *get_readbuffer_iter(void *p)
{
    ce_t* e = (ce_t*)p;
    return e->r;
}
/// @brief mark end of input, end of region or file
/// @param p read cache pointer
/// @param e cache storage in use
void notify_end_iter(void *p, void *e)
{
    rc_t *c = (rc_t*)p;
    c->sts = END;   //end
    c->tid = -2;    //reset as in start
    ret_cache(c, (ce_t*)e, 0);
}
/// @brief wrapper to add read to cache
/// @param c cache
/// @param s read to be added
/// @param sts status of cache, output
/// @return -1 on failure 0 on success
int addto_readcache_iter(void *c, void *s, cs *sts)
{
    return addto_readcache(c, s, sts);
}
/// @brief wrapper to process cached data
/// @param c read cache
/// @return 0 on success and -ve on failure
int process_readcache_iter(void *c)
{
    return process_readcache((rc_t*)c);
}
/// @brief wrapper to reset cache status
/// @param c read cache
void reset_readcache_iter(rc_t *c)
{
    reset_depth(c);
    c->sts = NOTREADY;
    c->tid = -2;
    c->w_st = c->w_en = c->w_en_old = -1;
}
