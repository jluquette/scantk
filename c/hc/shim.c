/*
 * C side of the Rust scantk hc (rust/hc): htslib reads and an embedded JVM (JNI invocation API).
 * Stage 1 prototype: Rust reads records with htslib, encodes them as BAM records (the bytes htsjdk's
 * BAMRecordCodec decodes) and hands a region's records to a Java static method.
 */
#define _POSIX_C_SOURCE 200809L  /* strdup under -std=c11 */
#include <jni.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <htslib/sam.h>
#include <htslib/hts.h>
#include <htslib/faidx.h>
#include <htslib/tbx.h>
#include <htslib/kstring.h>
#include <htslib/bgzf.h>

/* ---- reads ---- */

typedef struct {
    samFile *fp;
    sam_hdr_t *hdr;
    hts_idx_t *idx;
    hts_itr_t *itr;
    bam1_t *b;
    uint8_t *buf;   /* the current record, BAM-encoded with its block_size prefix */
    size_t cap;
    int pending;    /* the current record is not yet handed out (sk_reads_batch) */
    uint8_t *batch; /* sk_reads_batch: records, concatenated */
    size_t bcap;
    /* scantk hcpileup's single pass: every record read, in order, is also given to hook (pack_scan.c's
     * pk_unit_read); last_start: the last record's start; ended: the query has no more records */
    int (*hook)(void *, const bam1_t *);
    void *hctx;
    int64_t last_start;
    int ended;
} sk_reads;

void sk_reads_set_hook(sk_reads *r, int (*hook)(void *, const bam1_t *), void *ctx) { r->hook = hook; r->hctx = ctx; }

sk_reads *sk_reads_open(const char *path, const char *ref, int threads) {
    sk_reads *r = calloc(1, sizeof *r);
    if (!r) return NULL;
    r->fp = sam_open(path, "r");
    if (!r->fp) { free(r); return NULL; }
    if (ref && *ref) hts_set_fai_filename(r->fp, ref);
    if (threads > 0) hts_set_threads(r->fp, threads);
    r->hdr = sam_hdr_read(r->fp);
    if (strncmp(path, "crev:", 5) == 0) {
        /* htslib looks for a crev: URL's index as a local file; name it (the plugin serves reads.cram.crai) */
        size_t n = strlen(path);
        char *ix = malloc(n + 6);
        if (ix) { memcpy(ix, path, n); memcpy(ix + n, ".crai", 6); r->idx = sam_index_load2(r->fp, path, ix); free(ix); }
    } else {
        r->idx = sam_index_load(r->fp, path);
    }
    r->b = bam_init1();
    if (!r->hdr || !r->idx || !r->b) {
        if (r->b) bam_destroy1(r->b);
        if (r->idx) hts_idx_destroy(r->idx);
        if (r->hdr) sam_hdr_destroy(r->hdr);
        sam_close(r->fp);
        free(r);
        return NULL;
    }
    return r;
}

/* The header as SAM text (owned by htslib's header; valid until sk_reads_close). */
const char *sk_reads_header(sk_reads *r, size_t *len) {
    *len = sam_hdr_length(r->hdr);
    return sam_hdr_str(r->hdr);
}

int sk_reads_query(sk_reads *r, const char *region) {
    if (r->itr) hts_itr_destroy(r->itr);
    r->ended = 0; r->last_start = -1;
    r->itr = sam_itr_querys(r->idx, r->hdr, region);
    return r->itr ? 0 : -1;
}

/* Query by contig index and 0-based half-open [beg, end) (names may hold ':'). */
int sk_reads_queryi(sk_reads *r, int tid, int64_t beg, int64_t end) {
    if (r->itr) hts_itr_destroy(r->itr);
    r->pending = 0; r->ended = 0; r->last_start = -1;
    r->itr = sam_itr_queryi(r->idx, tid, beg, end);
    return r->itr ? 0 : -1;
}

/* Reads overlapping any of the regions (htslib region strings), each read once, in coordinate order. */
int sk_reads_query_multi(sk_reads *r, char **regs, unsigned n) {
    if (r->itr) hts_itr_destroy(r->itr);
    r->pending = 0; r->ended = 0; r->last_start = -1;
    r->itr = sam_itr_regarray(r->idx, r->hdr, regs, n);
    return r->itr ? 0 : -1;
}

int sk_reads_ncontigs(sk_reads *r) { return sam_hdr_nref(r->hdr); }
int64_t sk_reads_contig_len(sk_reads *r, int tid) { return (int64_t) sam_hdr_tid2len(r->hdr, tid); }

int sk_reads_tid(sk_reads *r, const char *name) { return sam_hdr_name2tid(r->hdr, name); }

static int put32(uint8_t *p, int32_t v) { memcpy(p, &v, 4); return 4; }   /* x86 and arm64: little endian */

/* Next record as BAM bytes (block_size, then the record); 1 = record, 0 = end, <0 = error. */
int sk_reads_next(sk_reads *r, const uint8_t **out, size_t *len) {
    if (r->ended) return 0;
    int ret = sam_itr_next(r->fp, r->itr, r->b);
    if (ret == -1) r->ended = 1;
    if (ret < 0) return ret == -1 ? 0 : ret;
    const bam1_t *b = r->b;
    r->last_start = b->core.pos;
    if (r->hook && r->hook(r->hctx, b) < 0) return -3;
    /* htslib pads the name with l_extranul NULs (to align the CIGAR); BAM on disk has none. */
    int lq = b->core.l_qname - b->core.l_extranul;
    size_t n = 4 + 32 + (size_t) b->l_data - b->core.l_extranul;
    if (n > r->cap) {
        size_t c = r->cap ? r->cap : 4096;
        while (c < n) c *= 2;
        uint8_t *q = realloc(r->buf, c);
        if (!q) return -2;
        r->buf = q;
        r->cap = c;
    }
    uint8_t *p = r->buf;
    p += put32(p, (int32_t) (n - 4));
    p += put32(p, b->core.tid);
    p += put32(p, (int32_t) b->core.pos);
    *p++ = (uint8_t) lq;
    *p++ = b->core.qual;
    uint16_t bin = b->core.bin; memcpy(p, &bin, 2); p += 2;
    uint16_t ncig = (uint16_t) b->core.n_cigar; memcpy(p, &ncig, 2); p += 2;
    uint16_t flag = b->core.flag; memcpy(p, &flag, 2); p += 2;
    p += put32(p, b->core.l_qseq);
    p += put32(p, b->core.mtid);
    p += put32(p, (int32_t) b->core.mpos);
    p += put32(p, (int32_t) b->core.isize);
    memcpy(p, b->data, (size_t) lq - 1);
    p[lq - 1] = 0;
    memcpy(p + lq, b->data + b->core.l_qname, (size_t) b->l_data - b->core.l_qname);
    *out = r->buf;
    *len = n;
    return 1;
}

/* Reads the query on (to the hook only) until a record starting at or after `until` (0-based) has been read, or
 * to its end. The records are not handed out: for after the hc's traversal of a unit. 0, or < 0 on error. */
int sk_reads_drain(sk_reads *r, int64_t until) {
    r->pending = 0;   /* already read (and given to the hook) */
    while (!r->ended && r->last_start < until) {
        const uint8_t *rec;
        size_t rl;
        int ret = sk_reads_next(r, &rec, &rl);
        if (ret < 0) return ret;
        if (ret == 0) break;
    }
    return 0;
}

/* The query's next records (at least one, then up to about `want` bytes), concatenated BAM-encoded.
 * Returns the count (0 = end, <0 = error); *out stays valid until the next call. */
int sk_reads_batch(sk_reads *r, size_t want, const uint8_t **out, size_t *len) {
    size_t used = 0;
    int n = 0;
    for (;;) {
        const uint8_t *rec;
        size_t rl;
        if (r->pending) {
            r->pending = 0;
            rec = r->buf;
            int32_t bs; memcpy(&bs, r->buf, 4); rl = (size_t) bs + 4;
        } else {
            int ret = sk_reads_next(r, &rec, &rl);
            if (ret < 0) return ret;
            if (ret == 0) break;
        }
        if (n > 0 && used + rl > want) { r->pending = 1; break; }
        if (used + rl > r->bcap) {
            size_t c = r->bcap ? r->bcap : 1 << 16;
            while (c < used + rl) c *= 2;
            uint8_t *q = realloc(r->batch, c);
            if (!q) return -2;
            r->batch = q;
            r->bcap = c;
        }
        memcpy(r->batch + used, rec, rl);
        used += rl;
        n++;
    }
    *out = r->batch;
    *len = used;
    return n;
}

/* ---- Reference (faidx), for the Rust region maker ---- */
void *sk_fai_load(const char *path) { return fai_load(path); }
void sk_fai_destroy(void *f) { if (f) fai_destroy((faidx_t *) f); }
/* Bases [beg, end] (0-based, inclusive) of contig, malloc'd (free with free()); NULL on error. */
char *sk_fai_fetch(void *f, const char *contig, int64_t beg, int64_t end, int64_t *len) {
    hts_pos_t l = 0;
    char *b = faidx_fetch_seq64((faidx_t *) f, contig, beg, end, &l);
    *len = l;
    return b;
}
void sk_free(void *p) { free(p); }

/* ---- 4e: dbSNP (--dbsnp) through tabix: the text lines of the records overlapping [beg, end) (0-based) ---- */

typedef struct { htsFile *fp; tbx_t *tbx; kstring_t line, out; } sk_tbx;

void *sk_tbx_open(const char *path) {
    sk_tbx *t = calloc(1, sizeof(sk_tbx));
    if (!t) return NULL;
    t->fp = hts_open(path, "r");
    if (t->fp && strncmp(path, "crev:", 5) == 0) {
        /* a CREV member (crev:FILE!/MEMBER): its index is the member MEMBER.tbi, read in place (htslib would
         * otherwise treat the path as remote and look for a local copy of the index) */
        kstring_t ix = {0, 0, NULL};
        t->tbx = ksprintf(&ix, "%s.tbi", path) >= 0 ? tbx_index_load3(path, ix.s, 0) : NULL;
        free(ix.s);
    } else {
        t->tbx = t->fp ? tbx_index_load3(path, NULL, HTS_IDX_SAVE_REMOTE) : NULL;
    }
    if (!t->tbx) {
        if (t->fp) hts_close(t->fp);
        free(t);
        return NULL;
    }
    return t;
}

/* Lines joined by '\n' into *out (owned by t, valid to the next call); -1 on error, else the count. */
int sk_tbx_fetch(void *h, const char *contig, int64_t beg, int64_t end, const char **out, size_t *len) {
    sk_tbx *t = h;
    t->out.l = 0;
    *out = "";
    *len = 0;
    int tid = tbx_name2id(t->tbx, contig);
    if (tid < 0) return 0;   /* a contig dbSNP lacks: no records */
    hts_itr_t *itr = tbx_itr_queryi(t->tbx, tid, beg, end);
    if (!itr) return -1;
    int n = 0, r;
    while ((r = tbx_itr_next(t->fp, t->tbx, itr, &t->line)) >= 0) {
        if (kputsn(t->line.s, t->line.l, &t->out) < 0 || kputc('\n', &t->out) < 0) { r = -2; break; }
        n++;
    }
    hts_itr_destroy(itr);
    if (r < -1) return -1;
    *out = t->out.s ? t->out.s : "";
    *len = t->out.l;
    return n;
}

/* genotype-gvcfs: a (bgzipped) text file read line by line, and a tabix index built for a written VCF. */
typedef struct { htsFile *fp; kstring_t line; } sk_text;
void *sk_text_open(const char *path) {
    sk_text *t = calloc(1, sizeof(sk_text));
    if (!t) return NULL;
    if (!(t->fp = hts_open(path, "r"))) { free(t); return NULL; }
    return t;
}
/* 0 and the line (without its newline; valid to the next call), 1 at the end, -1 on error */
int sk_text_getline(void *h, const char **out, size_t *len) {
    sk_text *t = h;
    int r = hts_getline(t->fp, '\n', &t->line);
    if (r == -1) return 1;
    if (r < -1) return -1;
    *out = t->line.s;
    *len = t->line.l;
    return 0;
}
void sk_text_close(void *h) { sk_text *t = h; if (!t) return; hts_close(t->fp); free(t->line.s); free(t); }
int sk_tbx_build_vcf(const char *path) { return tbx_index_build(path, 0, &tbx_conf_vcf); }

/* 4g (iii): the Rust-only hc's output: a BGZF file (NULL on error), its writes (0 or -1), and the tabix index. */
void *sk_bgzf_open(const char *path) { return bgzf_open(path, "w"); }
int sk_bgzf_write(void *h, const char *p, size_t n) { return bgzf_write((BGZF *) h, p, n) == (ssize_t) n ? 0 : -1; }
int sk_bgzf_close(void *h) { return bgzf_close((BGZF *) h); }
int sk_bgzf_mt(void *h, int n) { return bgzf_mt((BGZF *) h, n, 256); }
/* 4g (iii): flush-to-zero on the calling thread, as GKL's IntelPairHmm initNative sets it for GATK (MXCSR is
 * per thread; the JVM hc's computations all ran with it on). */
#if defined(__x86_64__) || defined(__i386__)
#include <xmmintrin.h>
void sk_set_ftz(void) { _MM_SET_FLUSH_ZERO_MODE(_MM_FLUSH_ZERO_ON); }
int sk_get_ftz(void) { return _MM_GET_FLUSH_ZERO_MODE() == _MM_FLUSH_ZERO_ON; }
#else
void sk_set_ftz(void) { }
int sk_get_ftz(void) { return -1; }
#endif
int sk_tbx_index_vcf(const char *path) { return tbx_index_build(path, 0, &tbx_conf_vcf); }

void sk_tbx_close(void *h) {
    sk_tbx *t = h;
    if (!t) return;
    tbx_destroy(t->tbx);
    hts_close(t->fp);
    free(t->line.s);
    free(t->out.s);
    free(t);
}

void sk_reads_close(sk_reads *r) {
    if (!r) return;
    free(r->batch);
    if (r->itr) hts_itr_destroy(r->itr);
    bam_destroy1(r->b);
    hts_idx_destroy(r->idx);
    sam_hdr_destroy(r->hdr);
    sam_close(r->fp);
    free(r->buf);
    free(r);
}

/* ---- embedded JVM ---- */

static JavaVM *jvm;

/* Starts the JVM (once per process). opts: JVM options such as -Djava.class.path=... and -Xmx... */
int sk_jvm_start(const char **opts, int nopts) {
    JavaVMOption *o = calloc((size_t) nopts, sizeof *o);
    if (!o) return -1;
    for (int i = 0; i < nopts; i++) o[i].optionString = (char *) opts[i];
    JavaVMInitArgs a;
    a.version = JNI_VERSION_10;
    a.nOptions = nopts;
    a.options = o;
    a.ignoreUnrecognized = JNI_FALSE;
    JNIEnv *env;
    int rc = JNI_CreateJavaVM(&jvm, (void **) &env, &a);
    free(o);
    return rc;
}

/* The calling thread's JNIEnv (attached as a daemon thread on first use). */
JNIEnv *sk_jvm_env(void) {
    JNIEnv *env;
    if ((*jvm)->GetEnv(jvm, (void **) &env, JNI_VERSION_10) == JNI_OK) return env;
    if ((*jvm)->AttachCurrentThreadAsDaemon(jvm, (void **) &env, NULL) != JNI_OK) return NULL;
    return env;
}

/* Prints and clears a pending Java exception; 1 if there was one. */
static int check(JNIEnv *env) {
    if (!(*env)->ExceptionCheck(env)) return 0;
    (*env)->ExceptionDescribe(env);
    (*env)->ExceptionClear(env);
    return 1;
}

static jclass server;
static jmethodID m_init, m_region;

/* RegionServer.init(byte[] samHeaderText, String reads, String ref): once, before any region. */
int sk_jvm_server_init(const char *header, size_t hlen, const char *reads, const char *ref) {
    JNIEnv *env = sk_jvm_env();
    if (!env) return -1;
    jclass c = (*env)->FindClass(env, "io/github/jluquette/scantk/hc/RegionServer");
    if (!c || check(env)) return -2;
    server = (*env)->NewGlobalRef(env, c);
    m_init = (*env)->GetStaticMethodID(env, server, "init", "([BLjava/lang/String;Ljava/lang/String;)V");
    m_region = (*env)->GetStaticMethodID(env, server, "region", "(Ljava/lang/String;[BI)J");
    if (!m_init || !m_region || check(env)) return -3;
    jbyteArray h = (*env)->NewByteArray(env, (jsize) hlen);
    (*env)->SetByteArrayRegion(env, h, 0, (jsize) hlen, (const jbyte *) header);
    jstring jr = (*env)->NewStringUTF(env, reads), jf = (*env)->NewStringUTF(env, ref);
    (*env)->CallStaticVoidMethod(env, server, m_init, h, jr, jf);
    (*env)->DeleteLocalRef(env, h);
    (*env)->DeleteLocalRef(env, jr);
    (*env)->DeleteLocalRef(env, jf);
    return check(env) ? -4 : 0;
}

/* RegionServer.region(String region, byte[] bamRecords, int n): returns the Java result (< 0: error). */
long sk_jvm_region(const char *region, const uint8_t *recs, size_t len, int n) {
    JNIEnv *env = sk_jvm_env();
    if (!env) return -100;
    jbyteArray a = (*env)->NewByteArray(env, (jsize) len);
    if (!a) { check(env); return -101; }
    (*env)->SetByteArrayRegion(env, a, 0, (jsize) len, (const jbyte *) recs);
    jstring jr = (*env)->NewStringUTF(env, region);
    jlong v = (*env)->CallStaticLongMethod(env, server, m_region, jr, a, (jint) n);
    (*env)->DeleteLocalRef(env, a);
    (*env)->DeleteLocalRef(env, jr);
    return check(env) ? -102 : (long) v;
}

/* ---- RustReads: native reads for the Java hc (pieces A and B, docs/notes/rust-hc.md) ----
 * The natives call the Rust source (rust/hc/src/source.rs), which reads through sk_reads above. */

typedef struct rs_source rs_source;
extern rs_source *rs_open(const char *path, const char *ref);
extern void rs_configure(rs_source *s, int n, const int *min, const int *max, int target);
extern int rs_query_multi(rs_source *s, char **regs, unsigned n);
extern int rs_batch(rs_source *s, size_t want, const uint8_t **out, size_t *len);
extern int rs_kept(rs_source *s, int k, int from, const uint32_t **out);
extern const char *rs_error(rs_source *s);
extern void rs_set_consts(rs_source *s, const double *d, int nd, int nj, const int *b);
extern int rs_activity(rs_source *s, int k, int64_t p, uint8_t ref, double *out);
extern void rs_set_region_args(rs_source *s, const int *b, double threshold, const double *kernel, int nk);
extern int rs_shard(rs_source *s, const char *contig, const int64_t *ivs, int niv, const int64_t *forced, int nf);
extern int rs_next_region(rs_source *s, int k, const int32_t **out);
extern int rs_lean_next(rs_source *s, int k, int low, const int32_t **out);
extern void rs_lean_reads(rs_source *s, const uint8_t **out, size_t *len);
extern int rs_lean_final(rs_source *s, const uint8_t **out, size_t *len);
extern int rs_lean_trim(rs_source *s, int64_t token, int64_t pad_s, int64_t pad_e, const uint8_t **out, size_t *len);
extern void rs_set_samples(rs_source *s, const uint8_t *ids, size_t nids, const int32_t *idx, int n);
extern int rs_lean_geno(rs_source *s, int64_t token, int64_t pad_s, int64_t pad_e, int min_mq, const int32_t **out);
extern void rs_reach(rs_source *s, int set, int64_t a, int64_t b, int64_t *out);
extern void rs_set_rc_consts(rs_source *s, const double *d, int nd, const int *b, const uint8_t *t);
extern int rs_set_dbsnp(rs_source *s, const char *path);
extern int rs_set_flow(rs_source *s, const int *ints, int n, const char *alleles);
extern int rs_flow(rs_source *s, int64_t token, const uint8_t **out, size_t *len);
extern int rs_lik_init(const int32_t *ints, const uint8_t *cache, int ncache);
extern int rs_events(const int32_t *ints, int nints, const uint8_t *bytes, int nbytes, const int32_t **out, size_t *len);
extern int rs_trim(const int32_t *ints, int nints, const uint8_t *bytes, int nbytes, const int32_t **out, size_t *len);
extern int rs_gls(const int32_t *ints, int nints, const uint8_t *bytes, int nbytes, const int32_t **out, size_t *len);
extern int rs_lean_region(rs_source *s, int64_t token, const int32_t *ints, int nints, const uint8_t *bytes, int nbytes,
                          const int32_t **out, size_t *len);
extern int rs_sites(const int32_t *ints, int nints, const uint8_t *bytes, int nbytes, const int32_t **out, size_t *len);
extern int rs_realign(const int32_t *ints, int nints, const uint8_t *bytes, int nbytes, const int32_t **out, size_t *len);
extern int rs_lik(const int32_t *ints, int nints, const uint8_t *bases, const uint8_t *quals, int nb, const uint8_t *bi,
                  int nbi, const uint8_t *bd, int nbd, const int32_t *hlens, int nh, const uint8_t *haps, int nhb,
                  double *out, uint8_t *quals_out);
extern int rs_refconf_given(rs_source *s, const int32_t *ints, int nreads, const int32_t *cig, int ncig,
                            const uint8_t *bases, const uint8_t *quals, int nbases, int64_t span_s, int64_t span_e,
                            int64_t pad_s, const uint8_t *refb, int nref, int32_t *out);
extern int rs_refconf(rs_source *s, const int32_t *hi, int nh, const int32_t *lo, int nl, int64_t span_s, int64_t span_e,
                      int64_t pad_s, int64_t pad_e, const uint8_t *ref, int nref, int32_t *out);
extern void rs_close(rs_source *s);
extern int rs_asm_init(const int32_t *ints, int n, const double *log10, int nlog);
extern int64_t rs_asm(const uint8_t *ref, int nref, const uint8_t *bases, const uint8_t *quals, const int32_t *lens,
                      const int32_t *samples, int n, int trace, const uint8_t **out);

#define SK_BATCH_BYTES (4u << 20)

static void throw_ise(JNIEnv *env, const char *m) {
    jclass e = (*env)->FindClass(env, "java/lang/IllegalStateException");
    (*env)->ThrowNew(env, e, m);
}

static jlong JNICALL rr_open(JNIEnv *env, jclass c, jstring path, jstring ref) {
    (void) c;
    const char *p = (*env)->GetStringUTFChars(env, path, NULL);
    const char *f = ref ? (*env)->GetStringUTFChars(env, ref, NULL) : NULL;
    rs_source *r = rs_open(p, f);
    (*env)->ReleaseStringUTFChars(env, path, p);
    if (f) (*env)->ReleaseStringUTFChars(env, ref, f);
    return (jlong) (intptr_t) r;
}

static void JNICALL rr_configure(JNIEnv *env, jclass c, jlong h, jintArray min, jintArray max, jint target) {
    (void) c;
    jsize n = (*env)->GetArrayLength(env, min);
    jint *a = (*env)->GetIntArrayElements(env, min, NULL), *b = (*env)->GetIntArrayElements(env, max, NULL);
    int *ia = malloc(sizeof(int) * (size_t) (n ? n : 1)), *ib = malloc(sizeof(int) * (size_t) (n ? n : 1));
    for (jsize i = 0; i < n; i++) { ia[i] = a[i]; ib[i] = b[i]; }
    rs_configure((rs_source *) (intptr_t) h, n, ia, ib, target);
    free(ia); free(ib);
    (*env)->ReleaseIntArrayElements(env, min, a, JNI_ABORT);
    (*env)->ReleaseIntArrayElements(env, max, b, JNI_ABORT);
}

/* Region strings (contig names holding ':' in braces, as htslib parses them); 0, or <0 if the query fails. */
static jint JNICALL rr_query_multi(JNIEnv *env, jclass c, jlong h, jobjectArray regions) {
    (void) c;
    jsize n = (*env)->GetArrayLength(env, regions);
    char **regs = calloc((size_t) n + 1, sizeof *regs);
    if (!regs) return -3;
    for (jsize i = 0; i < n; i++) {
        jstring s = (jstring) (*env)->GetObjectArrayElement(env, regions, i);
        const char *u = (*env)->GetStringUTFChars(env, s, NULL);
        regs[i] = strdup(u);
        (*env)->ReleaseStringUTFChars(env, s, u);
        (*env)->DeleteLocalRef(env, s);
    }
    int rc = rs_query_multi((rs_source *) (intptr_t) h, regs, (unsigned) n);   /* parsed; the strings are ours */
    for (jsize i = 0; i < n; i++) free(regs[i]);
    free(regs);
    return rc == 0 ? 0 : -2;
}

/* The query's next records as one byte[] (BAM-encoded, concatenated), or null at the end. */
static jbyteArray JNICALL rr_next(JNIEnv *env, jclass c, jlong h) {
    (void) c;
    rs_source *r = (rs_source *) (intptr_t) h;
    const uint8_t *p;
    size_t len;
    int n = rs_batch(r, SK_BATCH_BYTES, &p, &len);
    if (n < 0) { throw_ise(env, "htslib read error"); return NULL; }
    const char *e = rs_error(r);
    if (e) { throw_ise(env, e); return NULL; }
    if (n == 0) return NULL;
    jbyteArray a = (*env)->NewByteArray(env, (jsize) len);
    if (a) (*env)->SetByteArrayRegion(env, a, 0, (jsize) len, (const jbyte *) p);
    return a;
}

/* Branch k's kept read indices from `from` on (what Rust has finalized so far). */
static jintArray JNICALL rr_kept(JNIEnv *env, jclass c, jlong h, jint k, jint from) {
    (void) c;
    const uint32_t *p;
    int n = rs_kept((rs_source *) (intptr_t) h, k, from, &p);
    jintArray a = (*env)->NewIntArray(env, n);
    if (a && n > 0) (*env)->SetIntArrayRegion(env, a, 0, n, (const jint *) p);
    return a;
}

static void JNICALL rr_set_consts(JNIEnv *env, jclass c, jlong h, jdoubleArray d, jint nj, jintArray b) {
    (void) c;
    jsize nd = (*env)->GetArrayLength(env, d);
    jdouble *dv = (*env)->GetDoubleArrayElements(env, d, NULL);
    jint *bv = (*env)->GetIntArrayElements(env, b, NULL);
    int bi[3] = {bv[0], bv[1], bv[2]};
    rs_set_consts((rs_source *) (intptr_t) h, dv, nd, nj, bi);
    (*env)->ReleaseDoubleArrayElements(env, d, dv, JNI_ABORT);
    (*env)->ReleaseIntArrayElements(env, b, bv, JNI_ABORT);
}

/* Branch k's isActive state at 1-based pos: out[0..3] = prob, type, value; 0 or <0. */
static jint JNICALL rr_activity(JNIEnv *env, jclass c, jlong h, jint k, jint pos, jbyte ref, jdoubleArray out) {
    (void) c;
    double o[3];
    int rc = rs_activity((rs_source *) (intptr_t) h, k, pos, (uint8_t) ref, o);
    if (rc == 0) (*env)->SetDoubleArrayRegion(env, out, 0, 3, o);
    return rc;
}

/* Piece E: region settings; b = padding, min, max, max propagation, filter size. */
static void JNICALL rr_set_region_args(JNIEnv *env, jclass c, jlong h, jintArray b, jdouble thr, jdoubleArray kernel) {
    (void) c;
    if ((*env)->GetArrayLength(env, b) != 5) { throw_ise(env, "rs_set_region_args: bad array size"); return; }
    jint *bv = (*env)->GetIntArrayElements(env, b, NULL);
    jsize nk = (*env)->GetArrayLength(env, kernel);
    jdouble *kv = (*env)->GetDoubleArrayElements(env, kernel, NULL);
    int bi[5];
    for (int i = 0; i < 5; i++) bi[i] = bv[i];
    rs_set_region_args((rs_source *) (intptr_t) h, bi, thr, kv, nk);
    (*env)->ReleaseDoubleArrayElements(env, kernel, kv, JNI_ABORT);
    (*env)->ReleaseIntArrayElements(env, b, bv, JNI_ABORT);
}

/* Piece E: the shard's intervals and forced-allele spans (long pairs). */
static jint JNICALL rr_shard(JNIEnv *env, jclass c, jlong h, jstring contig, jlongArray ivs, jlongArray forced) {
    (void) c;
    const char *ct = (*env)->GetStringUTFChars(env, contig, NULL);
    jsize ni = (*env)->GetArrayLength(env, ivs), nf = (*env)->GetArrayLength(env, forced);
    jlong *iv = (*env)->GetLongArrayElements(env, ivs, NULL);
    jlong *fv = (*env)->GetLongArrayElements(env, forced, NULL);
    int rc = rs_shard((rs_source *) (intptr_t) h, ct, (const int64_t *) iv, ni / 2, (const int64_t *) fv, nf / 2);
    (*env)->ReleaseLongArrayElements(env, forced, fv, JNI_ABORT);
    (*env)->ReleaseLongArrayElements(env, ivs, iv, JNI_ABORT);
    (*env)->ReleaseStringUTFChars(env, contig, ct);
    return rc;
}

/* Piece E: branch k's next region (see source.rs rs_next_region). */
static jintArray JNICALL rr_next_region(JNIEnv *env, jclass c, jlong h, jint k) {
    (void) c;
    rs_source *r = (rs_source *) (intptr_t) h;
    const int32_t *p;
    int n = rs_next_region(r, k, &p);
    if (n < 0) {
        const char *e = rs_error(r);
        throw_ise(env, e ? e : "rs_next_region failed (no settings or shard)");
        return NULL;
    }
    jintArray a = (*env)->NewIntArray(env, n);
    if (a) (*env)->SetIntArrayRegion(env, a, 0, n, (const jint *) p);
    return a;
}

/* Lean mode: branch k's next region (see source.rs rs_lean_next). */
static jintArray JNICALL rr_lean_next(JNIEnv *env, jclass c, jlong h, jint k, jint low) {
    (void) c;
    rs_source *r = (rs_source *) (intptr_t) h;
    const int32_t *p;
    int n = rs_lean_next(r, k, low, &p);
    if (n < 0) {
        const char *e = rs_error(r);
        throw_ise(env, e ? e : "rs_lean_next failed");
        return NULL;
    }
    jintArray a = (*env)->NewIntArray(env, n);
    if (a) (*env)->SetIntArrayRegion(env, a, 0, n, (const jint *) p);
    return a;
}

/* Lean mode: the last active region's reads (BAM-encoded). */
static jbyteArray JNICALL rr_lean_reads(JNIEnv *env, jclass c, jlong h) {
    (void) c;
    const uint8_t *p;
    size_t len;
    rs_lean_reads((rs_source *) (intptr_t) h, &p, &len);
    jbyteArray a = (*env)->NewByteArray(env, (jsize) len);
    if (a && len) (*env)->SetByteArrayRegion(env, a, 0, (jsize) len, (const jbyte *) p);
    return a;
}

/* Lean mode: the last active region's finalized reads (BAM-encoded); null: finalize in Java. */
static jbyteArray JNICALL rr_lean_final(JNIEnv *env, jclass c, jlong h) {
    (void) c;
    rs_source *r = (rs_source *) (intptr_t) h;
    const uint8_t *p;
    size_t len;
    int n = rs_lean_final(r, &p, &len);
    if (n == -1) return NULL;
    if (n < 0) {
        const char *e = rs_error(r);
        throw_ise(env, e ? e : "rs_lean_final failed");
        return NULL;
    }
    jbyteArray a = (*env)->NewByteArray(env, (jsize) len);
    if (a && len) (*env)->SetByteArrayRegion(env, a, 0, (jsize) len, (const jbyte *) p);
    return a;
}

/* 4g (ii): the flow's settings (39 ints) and --alleles VCF path ("" none); 0 or throws. */
static void JNICALL rr_set_flow(JNIEnv *env, jclass c, jlong h, jintArray ints, jstring alleles) {
    (void) c;
    rs_source *r = (rs_source *) (intptr_t) h;
    jsize n = (*env)->GetArrayLength(env, ints);
    jint *v = (*env)->GetIntArrayElements(env, ints, NULL);
    int b[64];
    if (n > 64) n = 64;
    for (int i = 0; i < n; i++) b[i] = v[i];
    (*env)->ReleaseIntArrayElements(env, ints, v, JNI_ABORT);
    const char *p = (*env)->GetStringUTFChars(env, alleles, NULL);
    if (!p) return;
    int x = rs_set_flow(r, b, (int) n, p);
    (*env)->ReleaseStringUTFChars(env, alleles, p);
    if (x != 0) {
        const char *e = rs_error(r);
        throw_ise(env, e ? e : "rs_set_flow failed");
    }
}

/* 4g (ii): the last active region's VCF text from Rust's own flow; null: Java's path. */
static jbyteArray JNICALL rr_flow(JNIEnv *env, jclass c, jlong h, jlong token) {
    (void) c;
    rs_source *r = (rs_source *) (intptr_t) h;
    const uint8_t *p;
    size_t len;
    int n = rs_flow(r, token, &p, &len);
    if (n == 1) return NULL;
    if (n < 0) {
        const char *e = rs_error(r);
        throw_ise(env, e ? e : "rs_flow failed");
        return NULL;
    }
    jbyteArray a = (*env)->NewByteArray(env, (jsize) len);
    if (a && len) (*env)->SetByteArrayRegion(env, a, 0, (jsize) len, (const jbyte *) p);
    return a;
}

/* Lean mode: trimmed reads of rs_lean_final's reads (BAM-encoded); null: another token, trim in Java. */
static jbyteArray JNICALL rr_lean_trim(JNIEnv *env, jclass c, jlong h, jlong token, jint ps, jint pe) {
    (void) c;
    rs_source *r = (rs_source *) (intptr_t) h;
    const uint8_t *p;
    size_t len;
    int n = rs_lean_trim(r, token, ps, pe, &p, &len);
    if (n == -1) return NULL;
    if (n < 0) {
        const char *e = rs_error(r);
        throw_ise(env, e ? e : "rs_lean_trim failed");
        return NULL;
    }
    jbyteArray a = (*env)->NewByteArray(env, (jsize) len);
    if (a && len) (*env)->SetByteArrayRegion(env, a, 0, (jsize) len, (const jbyte *) p);
    return a;
}

/* Stage 4c: read group -> sample index. */
static void JNICALL rr_set_samples(JNIEnv *env, jclass c, jlong h, jbyteArray ids, jintArray idx) {
    (void) c;
    jsize nb = (*env)->GetArrayLength(env, ids), n = (*env)->GetArrayLength(env, idx);
    jbyte *bv = (*env)->GetByteArrayElements(env, ids, NULL);
    jint *iv = (*env)->GetIntArrayElements(env, idx, NULL);
    rs_set_samples((rs_source *) (intptr_t) h, (const uint8_t *) bv, (size_t) nb, (const int32_t *) iv, n);
    (*env)->ReleaseByteArrayElements(env, ids, bv, JNI_ABORT);
    (*env)->ReleaseIntArrayElements(env, idx, iv, JNI_ABORT);
}

/* Stage 4c: the genotyping reads' classes (rs_lean_geno); null for another token or an unknown sample. */
static jintArray JNICALL rr_lean_geno(JNIEnv *env, jclass c, jlong h, jlong token, jint ps, jint pe, jint minMq) {
    (void) c;
    rs_source *r = (rs_source *) (intptr_t) h;
    const int32_t *p = NULL;
    int n = rs_lean_geno(r, token, ps, pe, minMq, &p);
    if (n == -1) return NULL;
    if (n < 0) {
        const char *e = rs_error(r);
        throw_ise(env, e ? e : "rs_lean_geno failed");
        return NULL;
    }
    jintArray a = (*env)->NewIntArray(env, (jsize) n);
    if (a && n) (*env)->SetIntArrayRegion(env, a, 0, (jsize) n, (const jint *) p);
    return a;
}

/* Stage 4d (vi): the genotyping engine on Rust's own reads (rs_lean_region). */
static jintArray JNICALL rr_lean_region(JNIEnv *env, jclass c, jlong h, jlong token, jintArray ints, jbyteArray bytes) {
    (void) c;
    rs_source *r = (rs_source *) (intptr_t) h;
    jsize ni = (*env)->GetArrayLength(env, ints), nb = (*env)->GetArrayLength(env, bytes);
    jint *iv = (*env)->GetIntArrayElements(env, ints, NULL);
    jbyte *bv = (*env)->GetByteArrayElements(env, bytes, NULL);
    const int32_t *p = NULL;
    size_t len = 0;
    int n = rs_lean_region(r, token, (const int32_t *) iv, ni, (const uint8_t *) bv, nb, &p, &len);
    (*env)->ReleaseByteArrayElements(env, bytes, bv, JNI_ABORT);
    (*env)->ReleaseIntArrayElements(env, ints, iv, JNI_ABORT);
    if (n != 0) {
        const char *e = rs_error(r);
        throw_ise(env, e ? e : "rs_lean_region failed");
        return NULL;
    }
    jintArray a = (*env)->NewIntArray(env, (jsize) len);
    if (a && len) (*env)->SetIntArrayRegion(env, a, 0, (jsize) len, (const jint *) p);
    return a;
}

/* Unit cut bookkeeping: set (a, b) or get [reach, next reach]. */
static jlongArray JNICALL rr_reach(JNIEnv *env, jclass c, jlong h, jboolean set, jlong a, jlong b) {
    (void) c;
    int64_t o[2] = {0, 0};
    rs_reach((rs_source *) (intptr_t) h, set ? 1 : 0, a, b, o);
    jlongArray x = (*env)->NewLongArray(env, 2);
    if (x) (*env)->SetLongArrayRegion(env, x, 0, 2, (const jlong *) o);
    return x;
}

/* Piece D constants: d = indel GL vectors, b = 10 ints, t = 65536 intersect flags (see source.rs). */
static void JNICALL rr_set_rc_consts(JNIEnv *env, jclass c, jlong h, jdoubleArray d, jintArray b, jbyteArray t) {
    (void) c;
    jsize nd = (*env)->GetArrayLength(env, d);
    if ((*env)->GetArrayLength(env, b) != 10 || (*env)->GetArrayLength(env, t) != 65536) {
        throw_ise(env, "rs_set_rc_consts: bad array sizes");
        return;
    }
    jdouble *dv = (*env)->GetDoubleArrayElements(env, d, NULL);
    jint *bv = (*env)->GetIntArrayElements(env, b, NULL);
    jbyte *tv = (*env)->GetByteArrayElements(env, t, NULL);
    int bi[10];
    for (int i = 0; i < 10; i++) bi[i] = bv[i];
    rs_set_rc_consts((rs_source *) (intptr_t) h, dv, nd, bi, (const uint8_t *) tv);
    (*env)->ReleaseDoubleArrayElements(env, d, dv, JNI_ABORT);
    (*env)->ReleaseIntArrayElements(env, b, bv, JNI_ABORT);
    (*env)->ReleaseByteArrayElements(env, t, tv, JNI_ABORT);
}

/* 4e: the --dbsnp VCF (bgzipped, tabix-indexed), for rsIDs on Rust's variant records; 0 or -1. */
static jint JNICALL rr_set_dbsnp(JNIEnv *env, jclass c, jlong h, jstring path) {
    (void) c;
    const char *p = (*env)->GetStringUTFChars(env, path, NULL);
    if (!p) return -1;
    int r = rs_set_dbsnp((rs_source *) (intptr_t) h, p);
    (*env)->ReleaseStringUTFChars(env, path, p);
    return r;
}

/* Piece D: an inactive region's reference records (9 ints per span position into out); 0 or <0. */
static jint JNICALL rr_refconf(JNIEnv *env, jclass c, jlong h, jintArray hi, jintArray lo, jint ss, jint se, jint ps, jint pe,
                               jbyteArray ref, jintArray out) {
    (void) c;
    rs_source *r = (rs_source *) (intptr_t) h;
    jsize nh = (*env)->GetArrayLength(env, hi);
    jsize nl = lo ? (*env)->GetArrayLength(env, lo) : -1;
    jsize nref = (*env)->GetArrayLength(env, ref);
    jsize nout = (*env)->GetArrayLength(env, out);
    if (se < ss || nout < 9 * (se - ss + 1) || nref != pe - ps + 1 || ss < ps || se > pe) {
        throw_ise(env, "rs_refconf: bad arguments");
        return -3;
    }
    jint *hv = (*env)->GetIntArrayElements(env, hi, NULL);
    jint *lv = lo ? (*env)->GetIntArrayElements(env, lo, NULL) : NULL;
    jbyte *rv = (*env)->GetByteArrayElements(env, ref, NULL);
    jint *ov = (*env)->GetIntArrayElements(env, out, NULL);
    int rc = rs_refconf(r, (const int32_t *) hv, nh, (const int32_t *) lv, nl, ss, se, ps, pe, (const uint8_t *) rv, nref,
                        (int32_t *) ov);
    (*env)->ReleaseIntArrayElements(env, out, ov, rc == 0 ? 0 : JNI_ABORT);
    (*env)->ReleaseByteArrayElements(env, ref, rv, JNI_ABORT);
    if (lv) (*env)->ReleaseIntArrayElements(env, lo, lv, JNI_ABORT);
    (*env)->ReleaseIntArrayElements(env, hi, hv, JNI_ABORT);
    if (rc == -2) {
        const char *e = rs_error(r);
        throw_ise(env, e ? e : "rs_refconf failed");
    }
    return rc;
}

static jint JNICALL rr_refconf_given(JNIEnv *env, jclass c, jlong h, jintArray ints, jintArray cig, jbyteArray bases,
                                     jbyteArray quals, jint ss, jint se, jint ps, jbyteArray ref, jintArray out) {
    (void) c;
    rs_source *r = (rs_source *) (intptr_t) h;
    jsize ni = (*env)->GetArrayLength(env, ints), nc = (*env)->GetArrayLength(env, cig);
    jsize nb = (*env)->GetArrayLength(env, bases), nq = (*env)->GetArrayLength(env, quals);
    jsize nref = (*env)->GetArrayLength(env, ref), nout = (*env)->GetArrayLength(env, out);
    if (se < ss || ss < ps || ni % 6 != 0 || nb != nq || nout < 7 * (se - ss + 1) || (int64_t) se - ps >= nref) {
        throw_ise(env, "rs_refconf_given: bad arguments");
        return -3;
    }
    jint *iv = (*env)->GetIntArrayElements(env, ints, NULL);
    jint *cv = (*env)->GetIntArrayElements(env, cig, NULL);
    jbyte *bv = (*env)->GetByteArrayElements(env, bases, NULL);
    jbyte *qv = (*env)->GetByteArrayElements(env, quals, NULL);
    jbyte *rv = (*env)->GetByteArrayElements(env, ref, NULL);
    jint *ov = (*env)->GetIntArrayElements(env, out, NULL);
    int rc = rs_refconf_given(r, (const int32_t *) iv, ni / 6, (const int32_t *) cv, nc, (const uint8_t *) bv,
                              (const uint8_t *) qv, nb, ss, se, ps, (const uint8_t *) rv, nref, (int32_t *) ov);
    (*env)->ReleaseIntArrayElements(env, out, ov, rc == 0 ? 0 : JNI_ABORT);
    (*env)->ReleaseByteArrayElements(env, ref, rv, JNI_ABORT);
    (*env)->ReleaseByteArrayElements(env, quals, qv, JNI_ABORT);
    (*env)->ReleaseByteArrayElements(env, bases, bv, JNI_ABORT);
    (*env)->ReleaseIntArrayElements(env, cig, cv, JNI_ABORT);
    (*env)->ReleaseIntArrayElements(env, ints, iv, JNI_ABORT);
    if (rc == -2) {
        const char *e = rs_error(r);
        throw_ise(env, e ? e : "rs_refconf_given failed");
    }
    return rc;
}

/* Stage 3: read likelihoods' settings (once per process); the kernel (2 AVX-512, 1 AVX) or <0. */
static jint JNICALL rr_lik_init(JNIEnv *env, jclass c, jintArray ints, jbyteArray cache) {
    (void) c;
    if ((*env)->GetArrayLength(env, ints) < 4) { throw_ise(env, "rs_lik_init: bad arguments"); return -3; }
    jsize nc = (*env)->GetArrayLength(env, cache);
    jint *iv = (*env)->GetIntArrayElements(env, ints, NULL);
    jbyte *cv = (*env)->GetByteArrayElements(env, cache, NULL);
    int r = rs_lik_init((const int32_t *) iv, (const uint8_t *) cv, nc);
    (*env)->ReleaseByteArrayElements(env, cache, cv, JNI_ABORT);
    (*env)->ReleaseIntArrayElements(env, ints, iv, JNI_ABORT);
    return r;
}

/* Stage 3: one sample's read likelihoods (rust/hc/src/lik.rs); 0, or throws. */
static jint JNICALL rr_lik(JNIEnv *env, jclass c, jintArray ints, jbyteArray bases, jbyteArray quals, jbyteArray bi,
                           jbyteArray bd, jintArray hlens, jbyteArray haps, jdoubleArray out, jbyteArray qout) {
    (void) c;
    jsize ni = (*env)->GetArrayLength(env, ints), nb = (*env)->GetArrayLength(env, bases);
    jsize nbi = (*env)->GetArrayLength(env, bi), nbd = (*env)->GetArrayLength(env, bd);
    jsize nh = (*env)->GetArrayLength(env, hlens), nhb = (*env)->GetArrayLength(env, haps);
    if (ni % 4 != 0 || (*env)->GetArrayLength(env, quals) != nb || (*env)->GetArrayLength(env, qout) != nb
            || (*env)->GetArrayLength(env, out) != (ni / 4) * nh) {
        throw_ise(env, "rs_lik: bad arguments");
        return -3;
    }
    jint *iv = (*env)->GetIntArrayElements(env, ints, NULL);
    jbyte *bv = (*env)->GetByteArrayElements(env, bases, NULL);
    jbyte *qv = (*env)->GetByteArrayElements(env, quals, NULL);
    jbyte *biv = (*env)->GetByteArrayElements(env, bi, NULL);
    jbyte *bdv = (*env)->GetByteArrayElements(env, bd, NULL);
    jint *hv = (*env)->GetIntArrayElements(env, hlens, NULL);
    jbyte *hb = (*env)->GetByteArrayElements(env, haps, NULL);
    jdouble *ov = (*env)->GetDoubleArrayElements(env, out, NULL);
    jbyte *qo = (*env)->GetByteArrayElements(env, qout, NULL);
    int r = rs_lik((const int32_t *) iv, ni, (const uint8_t *) bv, (const uint8_t *) qv, nb, (const uint8_t *) biv, nbi,
                   (const uint8_t *) bdv, nbd, (const int32_t *) hv, nh, (const uint8_t *) hb, nhb, ov, (uint8_t *) qo);
    (*env)->ReleaseByteArrayElements(env, qout, qo, r == 0 ? 0 : JNI_ABORT);
    (*env)->ReleaseDoubleArrayElements(env, out, ov, r == 0 ? 0 : JNI_ABORT);
    (*env)->ReleaseByteArrayElements(env, haps, hb, JNI_ABORT);
    (*env)->ReleaseIntArrayElements(env, hlens, hv, JNI_ABORT);
    (*env)->ReleaseByteArrayElements(env, bd, bdv, JNI_ABORT);
    (*env)->ReleaseByteArrayElements(env, bi, biv, JNI_ABORT);
    (*env)->ReleaseByteArrayElements(env, quals, qv, JNI_ABORT);
    (*env)->ReleaseByteArrayElements(env, bases, bv, JNI_ABORT);
    (*env)->ReleaseIntArrayElements(env, ints, iv, JNI_ABORT);
    if (r != 0) throw_ise(env, "rs_lik failed (see stderr)");
    return r;
}

/* Stage 3, piece C: reads' new starts and CIGARs on their best haplotypes (rust/hc/src/realign.rs). */
static jintArray JNICALL rr_realign(JNIEnv *env, jclass c, jintArray ints, jbyteArray bytes) {
    (void) c;
    jsize ni = (*env)->GetArrayLength(env, ints), nb = (*env)->GetArrayLength(env, bytes);
    jint *iv = (*env)->GetIntArrayElements(env, ints, NULL);
    jbyte *bv = (*env)->GetByteArrayElements(env, bytes, NULL);
    const int32_t *p = NULL;
    size_t len = 0;
    int r = rs_realign((const int32_t *) iv, ni, (const uint8_t *) bv, nb, &p, &len);
    (*env)->ReleaseByteArrayElements(env, bytes, bv, JNI_ABORT);
    (*env)->ReleaseIntArrayElements(env, ints, iv, JNI_ABORT);
    if (r != 0) { throw_ise(env, "rs_realign failed (see stderr)"); return NULL; }
    jintArray a = (*env)->NewIntArray(env, (jsize) len);
    if (a && len) (*env)->SetIntArrayRegion(env, a, 0, (jsize) len, (const jint *) p);
    return a;
}

/* Stage 4: (int[], byte[]) -> int[] calls into rust/hc/src/geno.rs; an ISE on failure. */
typedef int (*rs_ib_fn)(const int32_t *, int, const uint8_t *, int, const int32_t **, size_t *);
static jintArray ib_call(JNIEnv *env, jintArray ints, jbyteArray bytes, rs_ib_fn f, const char *err) {
    jsize ni = (*env)->GetArrayLength(env, ints), nb = (*env)->GetArrayLength(env, bytes);
    jint *iv = (*env)->GetIntArrayElements(env, ints, NULL);
    jbyte *bv = (*env)->GetByteArrayElements(env, bytes, NULL);
    const int32_t *p = NULL;
    size_t len = 0;
    int r = f((const int32_t *) iv, ni, (const uint8_t *) bv, nb, &p, &len);
    (*env)->ReleaseByteArrayElements(env, bytes, bv, JNI_ABORT);
    (*env)->ReleaseIntArrayElements(env, ints, iv, JNI_ABORT);
    if (r != 0) { throw_ise(env, err); return NULL; }
    jintArray a = (*env)->NewIntArray(env, (jsize) len);
    if (a && len) (*env)->SetIntArrayRegion(env, a, 0, (jsize) len, (const jint *) p);
    return a;
}

/* Stage 4a: haplotype event maps. */
static jintArray JNICALL rr_events(JNIEnv *env, jclass c, jintArray ints, jbyteArray bytes) {
    (void) c;
    return ib_call(env, ints, bytes, rs_events, "rs_events failed (see stderr)");
}

/* Stage 4d (ii)-(iii): per-site PLs. */
static jintArray JNICALL rr_gls(JNIEnv *env, jclass c, jintArray ints, jbyteArray bytes) {
    (void) c;
    return ib_call(env, ints, bytes, rs_gls, "rs_gls failed (see stderr)");
}

/* Stage 4d (i): merged alleles and allele -> haplotype maps. */
static jintArray JNICALL rr_sites(JNIEnv *env, jclass c, jintArray ints, jbyteArray bytes) {
    (void) c;
    return ib_call(env, ints, bytes, rs_sites, "rs_sites failed (see stderr)");
}

/* Stage 4b: variation events and the trimmer's spans. */
static jintArray JNICALL rr_trim(JNIEnv *env, jclass c, jintArray ints, jbyteArray bytes) {
    (void) c;
    return ib_call(env, ints, bytes, rs_trim, "rs_trim failed (see stderr)");
}

static void JNICALL rr_close(JNIEnv *env, jclass c, jlong h) {
    (void) env; (void) c;
    rs_close((rs_source *) (intptr_t) h);
}

/* Stage 2: the assembler's settings (once per process); 0 or <0. */
static jint JNICALL rr_asm_init(JNIEnv *env, jclass c, jintArray ints, jdoubleArray log10) {
    (void) c;
    jsize ni = (*env)->GetArrayLength(env, ints), nl = (*env)->GetArrayLength(env, log10);
    jint *iv = (*env)->GetIntArrayElements(env, ints, NULL);
    jdouble *lv = (*env)->GetDoubleArrayElements(env, log10, NULL);
    int r = rs_asm_init((const int32_t *) iv, ni, lv, nl);
    (*env)->ReleaseIntArrayElements(env, ints, iv, JNI_ABORT);
    (*env)->ReleaseDoubleArrayElements(env, log10, lv, JNI_ABORT);
    return r;
}

/* Stage 2: one region's local assembly (rust/hc/src/asm); the encoded haplotypes, or an IllegalStateException. */
static jbyteArray JNICALL rr_asm(JNIEnv *env, jclass c, jbyteArray ref, jbyteArray bases, jbyteArray quals, jintArray lens,
                                 jintArray samples, jboolean trace) {
    (void) c;
    jsize nref = (*env)->GetArrayLength(env, ref), n = (*env)->GetArrayLength(env, lens);
    jbyte *rv = (*env)->GetByteArrayElements(env, ref, NULL);
    jbyte *bv = (*env)->GetByteArrayElements(env, bases, NULL);
    jbyte *qv = (*env)->GetByteArrayElements(env, quals, NULL);
    jint *lv = (*env)->GetIntArrayElements(env, lens, NULL);
    jint *sv = (*env)->GetIntArrayElements(env, samples, NULL);
    const uint8_t *p = NULL;
    int64_t len = rs_asm((const uint8_t *) rv, nref, (const uint8_t *) bv, (const uint8_t *) qv, (const int32_t *) lv,
                         (const int32_t *) sv, n, trace ? 1 : 0, &p);
    (*env)->ReleaseByteArrayElements(env, ref, rv, JNI_ABORT);
    (*env)->ReleaseByteArrayElements(env, bases, bv, JNI_ABORT);
    (*env)->ReleaseByteArrayElements(env, quals, qv, JNI_ABORT);
    (*env)->ReleaseIntArrayElements(env, lens, lv, JNI_ABORT);
    (*env)->ReleaseIntArrayElements(env, samples, sv, JNI_ABORT);
    if (len < 0) {
        char m[1024];
        size_t k = (size_t) -len < sizeof m - 1 ? (size_t) -len : sizeof m - 1;
        memcpy(m, p, k);
        m[k] = 0;
        throw_ise(env, m);
        return NULL;
    }
    if (!p) { throw_ise(env, "rs_asm: rs_asm_init was not called"); return NULL; }
    jbyteArray a = (*env)->NewByteArray(env, (jsize) len);
    if (a && len) (*env)->SetByteArrayRegion(env, a, 0, (jsize) len, (const jbyte *) p);
    return a;
}

/* Registers RustReads' natives (the class must be on the class path). */
int sk_jvm_register_reads(void) {
    JNIEnv *env = sk_jvm_env();
    if (!env) return -1;
    jclass c = (*env)->FindClass(env, "io/github/jluquette/scantk/hc/RustReads");
    if (!c || check(env)) return -2;
    JNINativeMethod m[] = {
        {"nOpen", "(Ljava/lang/String;Ljava/lang/String;)J", (void *) rr_open},
        {"nConfigure", "(J[I[II)V", (void *) rr_configure},
        {"nQueryMulti", "(J[Ljava/lang/String;)I", (void *) rr_query_multi},
        {"nNext", "(J)[B", (void *) rr_next},
        {"nKept", "(JII)[I", (void *) rr_kept},
        {"nSetConsts", "(J[DI[I)V", (void *) rr_set_consts},
        {"nActivity", "(JIIB[D)I", (void *) rr_activity},
        {"nSetRegionArgs", "(J[ID[D)V", (void *) rr_set_region_args},
        {"nShard", "(JLjava/lang/String;[J[J)I", (void *) rr_shard},
        {"nNextRegion", "(JI)[I", (void *) rr_next_region},
        {"nLeanNext", "(JII)[I", (void *) rr_lean_next},
        {"nLeanReads", "(J)[B", (void *) rr_lean_reads},
        {"nLeanFinal", "(J)[B", (void *) rr_lean_final},
        {"nLeanTrim", "(JJII)[B", (void *) rr_lean_trim},
        {"nSetSamples", "(J[B[I)V", (void *) rr_set_samples},
        {"nLeanGeno", "(JJIII)[I", (void *) rr_lean_geno},
        {"nLeanRegion", "(JJ[I[B)[I", (void *) rr_lean_region},
        {"nReach", "(JZJJ)[J", (void *) rr_reach},
        {"nSetRcConsts", "(J[D[I[B)V", (void *) rr_set_rc_consts},
        {"nSetDbsnp", "(JLjava/lang/String;)I", (void *) rr_set_dbsnp},
        {"nSetFlow", "(J[ILjava/lang/String;)V", (void *) rr_set_flow},
        {"nFlow", "(JJ)[B", (void *) rr_flow},
        {"nRefConf", "(J[I[IIIII[B[I)I", (void *) rr_refconf},
        {"nRefConfGiven", "(J[I[I[B[BIII[B[I)I", (void *) rr_refconf_given},
        {"nClose", "(J)V", (void *) rr_close},
        {"nLikInit", "([I[B)I", (void *) rr_lik_init},
        {"nLik", "([I[B[B[B[B[I[B[D[B)I", (void *) rr_lik},
        {"nRealign", "([I[B)[I", (void *) rr_realign},
        {"nEvents", "([I[B)[I", (void *) rr_events},
        {"nTrim", "([I[B)[I", (void *) rr_trim},
        {"nSites", "([I[B)[I", (void *) rr_sites},
        {"nGls", "([I[B)[I", (void *) rr_gls},
        {"nAsmInit", "([I[D)I", (void *) rr_asm_init},
        {"nAsm", "([B[B[B[I[IZ)[B", (void *) rr_asm},
    };
    if ((*env)->RegisterNatives(env, c, m, sizeof m / sizeof m[0]) != 0 || check(env)) return -3;
    return 0;
}

/* Calls MAINCLASS.main(args) (class name with dots or slashes); 0, or 1 on a Java exception.
 * A tool that calls System.exit ends the process there, as with the java launcher. */
int sk_jvm_run_main(const char *mainclass, const char **args, int nargs) {
    JNIEnv *env = sk_jvm_env();
    if (!env) return -1;
    char *name = strdup(mainclass);
    if (!name) return -1;
    for (char *q = name; *q; q++) if (*q == '.') *q = '/';
    jclass c = (*env)->FindClass(env, name);
    free(name);
    if (!c || check(env)) return -2;
    jmethodID m = (*env)->GetStaticMethodID(env, c, "main", "([Ljava/lang/String;)V");
    if (!m || check(env)) return -3;
    jclass sc = (*env)->FindClass(env, "java/lang/String");
    jobjectArray a = (*env)->NewObjectArray(env, nargs, sc, NULL);
    for (int i = 0; i < nargs; i++) {
        jstring s = (*env)->NewStringUTF(env, args[i]);
        (*env)->SetObjectArrayElement(env, a, i, s);
        (*env)->DeleteLocalRef(env, s);
    }
    (*env)->CallStaticVoidMethod(env, c, m, a);
    return check(env) ? 1 : 0;
}

/* After main returns: waits for the JVM's non-daemon threads, as the java launcher does. */
void sk_jvm_destroy(void) {
    (*jvm)->DetachCurrentThread(jvm);
    (*jvm)->DestroyJavaVM(jvm);
}

/* Tabix index built while writing (scantk-hc-rs hc): the workers parse their own lines (hcmain.rs
 * parse_line: tabix's VCF rule), the writer pushes every record with the virtual offset a reader would see
 * after it, and sk_tbx_idx_save finishes and saves the index as tbx_index_build does (same meta:
 * tbx_conf_vcf + names; little-endian hosts, as tbx_set_meta writes there). */
uint64_t sk_bgzf_tell(void *h) { return bgzf_tell((BGZF *) h); }
void *sk_tbx_idx_new(uint64_t off0) { return hts_idx_init(0, HTS_FMT_TBI, off0, 14, 5); }
int sk_tbx_idx_push(void *idx, int tid, int64_t beg, int64_t end, uint64_t off) {
    return hts_idx_push((hts_idx_t *) idx, tid, beg, end, off, 1);
}
/* names: the contigs in tid order, each NUL-terminated (l_nm bytes in all) */
int sk_tbx_idx_save(void *h, uint64_t final_off, const char *names, int l_nm, const char *path) {
    hts_idx_t *idx = h;
    int ret = -1;
    if (hts_idx_finish(idx, final_off) == 0) {
        uint32_t x[7];
        uint8_t *meta = malloc(28 + (size_t) l_nm);
        if (meta) {
            memcpy(x, &tbx_conf_vcf, 24);
            x[6] = (uint32_t) l_nm;
            memcpy(meta, x, 28);
            memcpy(meta + 28, names, (size_t) l_nm);
            if (hts_idx_set_meta(idx, 28 + l_nm, meta, 0) == 0)
                ret = hts_idx_save_as(idx, path, NULL, HTS_FMT_TBI);
            else
                free(meta);
        }
    }
    hts_idx_destroy(idx);
    return ret;
}

/* htslib 1.25's bgzf_compress (libdeflate build) at the default level (-1 -> 6 -> libdeflate 7), the same
 * bytes, but with one compressor per thread: htslib allocates and frees one per block, and the churn of
 * that large allocation (malloc trimming and re-faulting it) cost more system time than the compression.
 * The compressor is freed when its thread exits. */
#include <libdeflate.h>
#include <pthread.h>
static pthread_key_t sk_z_key;
static pthread_once_t sk_z_once = PTHREAD_ONCE_INIT;
static void sk_z_free(void *z) { libdeflate_free_compressor(z); }
static void sk_z_init(void) { pthread_key_create(&sk_z_key, sk_z_free); }
int sk_bgzf_compress(void *_dst, size_t *dlen, const void *src, size_t slen) {
    uint8_t *dst = _dst;
    if (slen == 0) {
        if (*dlen < 28) return -1;
        memcpy(dst, "\037\213\010\4\0\0\0\0\0\377\6\0\102\103\2\0\033\0\3\0\0\0\0\0\0\0\0\0", 28);
        *dlen = 28;
        return 0;
    }
    pthread_once(&sk_z_once, sk_z_init);
    struct libdeflate_compressor *z = pthread_getspecific(sk_z_key);
    if (!z) {
        if (!(z = libdeflate_alloc_compressor(7))) return -1;
        pthread_setspecific(sk_z_key, z);
    }
    if (*dlen < 18 + 8) return -1;
    size_t clen = libdeflate_deflate_compress(z, src, slen, dst + 18, *dlen - 18 - 8);
    if (clen == 0) return -1;
    size_t n = clen + 18 + 8;
    *dlen = n;
    memcpy(dst, "\037\213\010\4\0\0\0\0\0\377\6\0\102\103\2\0", 16);
    dst[16] = (uint8_t) ((n - 1) & 0xff);
    dst[17] = (uint8_t) (((n - 1) >> 8) & 0xff);
    uint32_t crc = libdeflate_crc32(0, src, slen);
    uint32_t len = (uint32_t) slen;
    for (int i = 0; i < 4; i++) {
        dst[n - 8 + i] = (uint8_t) (crc >> (8 * i));
        dst[n - 4 + i] = (uint8_t) (len >> (8 * i));
    }
    return 0;
}
