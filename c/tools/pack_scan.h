/* scantk hcpileup: pack's scan of the GVCF (the positions to pile up and the background tables), done on the
 * hc's own GVCF lines as its workers write them, instead of pack reading the GVCF text back
 * (docs/notes/ireads-plan.md, stage B).
 *
 * Each hc work unit scans its final lines (pk_unit_line, worker thread), in the unit's position order; the
 * writer commits units in output order (pk_commit). Background counts are sums, so each unit adds to a
 * counting table it borrows from a pool (one per concurrently scanning unit) and returns at pk_unit_done.
 * The positions to pile up are kept per contig, compactly (about 2 bytes each: position delta and reference
 * base in one varint; the call alleles at pos-1, when there are any, in a side list), until pack reads them
 * (pk_take_contig). Everything is computed by the same code as pack's own scan (gvcf_pile.c's record, pack_bg.c's
 * bg_record), so the CREV is the same. */
#ifndef SCANTK_PACK_SCAN_H
#define SCANTK_PACK_SCAN_H

#include "gvcf_pile.h"
#include "pack_bg.h"

typedef struct pk_scan pk_scan_t;
typedef struct pk_unit pk_unit_t;

/* ref: the reference FASTA (with .fai); bulks: pack's -b CREVs; pmin: --pileup-min-alt; nacc: counting tables made
 * now, on the calling thread (one per hc worker): made later on a worker, they would sit on top of its malloc arena
 * and keep the hc's freed memory from going back. NULL on error. */
pk_scan_t *pk_scan_new(const char *tool, const char *ref, char **bulks, int nbulk, int pmin, int nacc);
void pk_scan_free(pk_scan_t *s);

/* A unit's scan (worker thread). Lines come without their newline, in position order, one contig per unit. */
pk_unit_t *pk_unit_new(pk_scan_t *s);
int pk_unit_line(pk_unit_t *u, const char *line, size_t len);
int pk_unit_done(pk_unit_t *u);            /* the unit's lines are all given: its counting table goes back */
/* In output order (the writer): the unit's positions join its contig's; the unit is freed. 0, or -1 (printed). */
int pk_commit(pk_scan_t *s, pk_unit_t *u);
void pk_unit_free(pk_unit_t *u);           /* a unit not committed (an error path) */

/* For pack: the contig's coverage (first and last position) and its positions to pile up, as pack's own scan
 * gives them (T->v and pv[i] allocated; the compact copy is freed). 1 if the hc wrote no records for chrom, 0,
 * or -1. After the last pk_commit. */
int pk_take_contig(pk_scan_t *s, const char *chrom, long long *first, long long *last, trigs_t *T, char ***pv);
/* The background counts of every unit (after the last pk_commit), and the settings the scan used. */
int pk_acc(pk_scan_t *s, bgacc_t *dst);
int pk_pmin(const pk_scan_t *s);
int pk_nbulk(const pk_scan_t *s);
/* Bytes held for the positions to pile up (compact), for the log. */
size_t pk_bytes(const pk_scan_t *s);

/* pack_main uses this scan instead of reading the GVCFs (set by scantk hcpileup before it calls pack_main). */
extern pk_scan_t *pack_prescanned;
/* Set by scantk hcpileup: the GVCFs are its own hc's temporary files, so the manifest names the command
 * ("gvcfs_from") instead of their file names ("gvcf_sources"). */
extern int pack_gvcfs_from_hc;
/* Set by scantk hcpileup: the GVCFs (-g crev:OUT.tmp!/hc/CHROM.g.vcf.gz, one per chromosome) are already
 * members of OUT.tmp, the CREV being built, with their indexes; pack adds its members to that file. */
extern int pack_gvcfs_in_crev;
/* Set by scantk hcpileup --is-bulk (with pack_gvcfs_in_crev): the bulk is genotyped already (scantk
 * genotype-gvcfs on the GVCF members): OUT.tmp.bulk.CHROM.genotyped.vcf.gz and .forced.vcf.gz (with .tbi)
 * exist; pack adds them as the bulk/ members and removes them. */
extern int pack_bulk_genotyped;

#endif
