/*
 * C side of the Rust scantk hc (rust/hc): htslib reads and an embedded JVM (JNI invocation API).
 * Stage 1 prototype: Rust reads records with htslib, encodes them as BAM records (the bytes htsjdk's
 * BAMRecordCodec decodes) and hands a region's records to a Java static method.
 */
#include <jni.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <htslib/sam.h>
#include <htslib/hts.h>

/* ---- reads ---- */

typedef struct {
    samFile *fp;
    sam_hdr_t *hdr;
    hts_idx_t *idx;
    hts_itr_t *itr;
    bam1_t *b;
    uint8_t *buf;   /* the current record, BAM-encoded with its block_size prefix */
    size_t cap;
} sk_reads;

sk_reads *sk_reads_open(const char *path, const char *ref, int threads) {
    sk_reads *r = calloc(1, sizeof *r);
    if (!r) return NULL;
    r->fp = sam_open(path, "r");
    if (!r->fp) { free(r); return NULL; }
    if (ref && *ref) hts_set_fai_filename(r->fp, ref);
    if (threads > 0) hts_set_threads(r->fp, threads);
    r->hdr = sam_hdr_read(r->fp);
    r->idx = sam_index_load(r->fp, path);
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
    r->itr = sam_itr_querys(r->idx, r->hdr, region);
    return r->itr ? 0 : -1;
}

static int put32(uint8_t *p, int32_t v) { memcpy(p, &v, 4); return 4; }   /* x86 and arm64: little endian */

/* Next record as BAM bytes (block_size, then the record); 1 = record, 0 = end, <0 = error. */
int sk_reads_next(sk_reads *r, const uint8_t **out, size_t *len) {
    int ret = sam_itr_next(r->fp, r->itr, r->b);
    if (ret < 0) return ret == -1 ? 0 : ret;
    const bam1_t *b = r->b;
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

void sk_reads_close(sk_reads *r) {
    if (!r) return;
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
