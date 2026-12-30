# The genome-wide part of scantk refine (step 3 of the three-step model) for one cell. scantk refine
# runs it after scoring every chromosome; it is not a command of its own.
#
# Reads the cell's per-chromosome tables from scantk refine (hc-score's table, the annotation table
# and the depth table of every chromosome) and runs what r-scan2's run_pipeline() does after its
# chunked part, with r-scan2's own functions where they take plain tables:
#   somatic candidates      annotate_gatk_candidate_loci(mode='new')'s rule, written out below
#                           because that function needs the integrated table's columns
#   static filter           the AND of hc-score's twelve tests (compute_static_filters(mode='new'))
#   resampled training      scantk:::resample_germline(), M=20, seed 0 (gatk_resample_training_sites())
#   FDR prior data          compute_fdr_prior_data_for_candidates()     (compute_fdr_prior_data, new)
#   FDR                     estimate_fdr_priors(), lysis/mda FDR          (compute_fdr, new)
#   calls                   call_mutations()'s pass and training.pass rules
#   burdens                 scantk:::compute_mutburden_helper() on the depth profile
# Not done here (logged in docs/notes/hc-dev-log.md): sensitivity models, mutation signature
# rescue (it needs all cells), the cross-sample panel (csf.test is TRUE; unique.cells and unique.donors are
# 0 as in SCAN2 without a panel, so indels are not passed), sex chromosome burdens.
#
# Usage: Rscript scantk-refine-genome.R --cell NAME --genome hs37d5|hg38 --out PREFIX
#            [--target-fdr 0.01] [--snv-min-sc-alt 2 ...] [--panel PANEL.tab.gz]
#            [--amp PTA|MDA --ref FASTA [--mutsigs-bcftools BCFTOOLS]] CHROM:SCORES:ANNOT:DEPTH ...
# --panel (make_panel.R's panel.tab.gz) sets the panel columns and csf.test as r-scan2 does; --amp MDA
# computes mda.indel.artifact.test from bcftools +mutsigs ID83 channels. Without them, as before.
# Writes PREFIX.calls.tsv (passing sites), PREFIX.burden.tsv, PREFIX.summary.tsv,
# PREFIX.table.tsv.gz (the columns this step adds, for every row, keyed by chr, pos, refnt, altnt:
# with the per-chromosome tables it makes the full table) and PREFIX.objects.rds (the FDR prior
# data, burden lists, resampling summaries, sfp and the depth table). scantk refine stores them in
# the CREV as refine/calls.tsv, burden.tsv, summary.tsv, genome.tsv.gz and genome.rds.

suppressPackageStartupMessages({ library(scantk); library(data.table) })

args <- commandArgs(trailingOnly=TRUE)
opt <- list(`target-fdr`=0.01, genome='hs37d5',
    `snv-min-sc-alt`=2, `snv-min-sc-dp`=6, `snv-min-bulk-dp`=11, `snv-max-bulk-alt`=0,
    `indel-min-sc-alt`=2, `indel-min-sc-dp`=10, `indel-min-bulk-dp`=11, `indel-max-bulk-alt`=0)
inputs <- character(0)
i <- 1
while (i <= length(args)) {
    a <- args[i]
    if (startsWith(a, '--')) {
        k <- substring(a, 3)
        if (i == length(args)) stop(a, ' needs a value')
        opt[[k]] <- args[i+1]
        i <- i + 2
    } else {
        inputs <- c(inputs, a)
        i <- i + 1
    }
}
for (k in c('cell', 'out')) if (is.null(opt[[k]])) stop('--', k, ' is required')
if (length(inputs) == 0) stop('no CHROM:SCORES:ANNOT:DEPTH inputs')
num <- function(k) as.numeric(opt[[k]])
sfp <- setNames(lapply(c('snv', 'indel'), function(mt) list(
    min.sc.alt=num(paste0(mt, '-min-sc-alt')), min.sc.dp=num(paste0(mt, '-min-sc-dp')),
    min.bulk.dp=num(paste0(mt, '-min-bulk-dp')), max.bulk.alt=num(paste0(mt, '-max-bulk-alt')),
    max.bulk.af=1, max.bulk.binom.prob=1)), c('snv', 'indel'))
target.fdr <- num('target-fdr')
t0 <- Sys.time()

# ---- read the chromosomes ----
parts <- lapply(strsplit(inputs, ':', fixed=TRUE), function(f) {
    if (length(f) != 4) stop('inputs are CHROM:SCORES:ANNOT:DEPTH')
    s <- fread(cmd=paste('gzip -dc', shQuote(f[2])), sep='\t', colClasses=list(character=c('#chr', 'dbsnp', 'phased.gt', 'bulk.gt', 'sc.gt')))
    setnames(s, '#chr', 'chr')
    a <- fread(cmd=paste('gzip -dc', shQuote(f[3])), sep='\t', colClasses=list(character='#chr'))
    setnames(a, '#chr', 'chr')
    if (nrow(a) != nrow(s) || any(a$pos != s$pos) || any(a$refnt != s$refnt) || any(a$altnt != s$altnt))
        stop(f[3], ': not row-aligned with ', f[2])
    s[, c('talt', 'run.unique.cells') := a[, .(talt, unique.cells)]]
    if (any(s$chr != f[1])) stop(f[2], ': not all rows are on ', f[1])
    d <- fread(cmd=paste('gzip -dc', shQuote(f[4])), sep='\t', skip='#cell_dp')
    list(s=s, d=d)
})
gatk <- rbindlist(lapply(parts, `[[`, 's'))
# No cross-sample panel yet: as SCAN2 without one (annotate_gatk_panel), unique.cells and unique.donors
# are 0, so call_mutations' rule suppresses all indels. The run's own count (cells + bulk with alt reads,
# from collate) is kept as run.unique.cells; it is not a panel (Joe, 2026-12-20: match SCAN2).
gatk[, c('unique.cells', 'unique.donors') := list(0L, 0L)]

# --panel PANEL.tab.gz (make_panel.R output): as annotate_gatk_panel(), joined on (chr, pos), and
# csf.test as compute_static_filters(): SNVs TRUE (panel.use=FALSE); indels absent from the panel
# (panel.allow.missing=TRUE), or unique.donors <= 1, or max.out <= 2.
if (!is.null(opt$panel)) {
    panel <- fread(cmd=paste('gzip -dc', shQuote(opt$panel)), sep='\t', colClasses=list(character='#chr'))
    setnames(panel, '#chr', 'chr')
    pcols <- c('nalleles', 'unique.donors', 'unique.cells', 'unique.bulks', 'max.out', 'sum.out', 'sum.bulk')
    gatk[, (pcols) := NA_integer_]
    gatk[panel, on=.(chr, pos), (pcols) := mget(paste0('i.', pcols))]
    gatk[, csf.test := muttype == 'snv' | is.na(unique.donors) | unique.donors <= 1 | max.out <= 2]
    cat(sprintf('panel %s: %d rows; indel rows in panel %d of %d, csf.test FALSE %d\n', opt$panel, nrow(panel),
        gatk[muttype == 'indel', sum(!is.na(unique.donors))], gatk[muttype == 'indel', .N],
        gatk[muttype == 'indel', sum(!csf.test)]))
}

# --amp MDA: mda.indel.artifact.test as compute_static_filters(): the indel's ID83 channel (bcftools
# +mutsigs, as classic's tablefy step; --ref FASTA, the plugin's bcftools from --mutsigs-bcftools or
# $MUTSIGS_BCFTOOLS_DIR) is not one of r-scan2's mda.indel.artifact.mutsigs. hc-score leaves it NA.
if (toupper(opt$amp %||% 'PTA') == 'MDA' && gatk[muttype == 'indel', .N] > 0) {
    if (is.null(opt$ref)) stop('--amp MDA needs --ref FASTA (indel mutation signature channels)')
    bt <- opt[['mutsigs-bcftools']] %||%
        (if (nzchar(Sys.getenv('MUTSIGS_BCFTOOLS_DIR'))) file.path(Sys.getenv('MUTSIGS_BCFTOOLS_DIR'), 'bcftools') else 'bcftools')
    ind <- unique(gatk[muttype == 'indel', .(chr, pos, refnt, altnt)])
    vcf <- tempfile(fileext='.vcf')
    writeLines(c('##fileformat=VCFv4.2', paste0('##contig=<ID=', unique(ind$chr), '>'),
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO'), vcf)
    # ID = row number: the plugin needs left-aligned, trimmed alleles (some collate alleles are not), so
    # bcftools norm first and map the channel back to the original allele through ID
    ind[, id := .I]
    fwrite(ind[, .(chr, pos, id, refnt, altnt, '.', '.', '.')], vcf, sep='\t', append=TRUE, col.names=FALSE)
    ms <- fread(cmd=paste(shQuote(bt), 'norm -f', shQuote(opt$ref), '-c w -Ou', shQuote(vcf), '2>/dev/null |',
        shQuote(bt), 'sort -Ou 2>/dev/null |', shQuote(bt), '+mutsigs -Ou -- -f', shQuote(opt$ref), '--info |',
        shQuote(bt), "query -f '%ID\\t%INFO/ID83\\n'"), sep='\t', header=FALSE, col.names=c('id', 'mutsig'),
        colClasses=list(character=2))
    unlink(vcf)
    if (nrow(ms) != nrow(ind)) stop('bcftools +mutsigs returned ', nrow(ms), ' rows for ', nrow(ind), ' indels')
    ind[ms, on='id', mutsig := scantk:::mutsig_from_plugin(i.mutsig)]
    gatk[ind, on=.(chr, pos, refnt, altnt), mutsig := i.mutsig]
    gatk[muttype == 'indel', mda.indel.artifact.test := !(mutsig %in% scantk:::mda.indel.artifact.mutsigs)]
    cat(sprintf('MDA indel artifact test: %d indel rows, %d FALSE\n', gatk[muttype == 'indel', .N],
        gatk[muttype == 'indel', sum(!mda.indel.artifact.test)]))
}

# depth profile: autosomes summed, as digest_depth_profile()'s dptab (rows cell DP, columns bulk DP)
chroms <- sapply(strsplit(inputs, ':', fixed=TRUE), `[`, 1)
auto <- !(sub('^chr', '', chroms) %in% c('X', 'Y', 'M', 'MT'))
clamp <- 500
dptab <- matrix(0, nrow=clamp+1, ncol=clamp+1, dimnames=list(as.character(0:clamp), as.character(0:clamp)))
for (p in parts[auto]) {
    d <- p$d
    setnames(d, 1:3, c('c', 'b', 'n'))
    dptab[cbind(d$c+1, d$b+1)] <- dptab[cbind(d$c+1, d$b+1)] + d$n
}

# ---- candidates and the static filter ----
lg <- function(x) as.logical(x)
tests <- c('cigar.id.test', 'cigar.hs.test', 'lowmq.test', 'dp.test', 'abc.test', 'min.sc.alt.test',
    'max.bulk.alt.test', 'max.bulk.af.test', 'max.bulk.binom.prob.test', 'dbsnp.test', 'csf.test', 'mda.indel.artifact.test')
gatk[, static.filter := Reduce(`&`, lapply(tests, function(t) lg(get(t))))]
gatk[, training.site := lg(training.site)]
gatk[, somatic.candidate :=
    ((muttype == 'snv' & balt <= sfp$snv$max.bulk.alt & bulk.dp >= sfp$snv$min.bulk.dp &
        !is.na(bulk.af) & bulk.af <= sfp$snv$max.bulk.af &
        !is.na(bulk.binom.prob) & bulk.binom.prob <= sfp$snv$max.bulk.binom.prob &
        (is.na(balt.lowmq) | balt.lowmq <= sfp$snv$max.bulk.alt) & bulk.gt == '0/0') |
     (muttype == 'indel' & balt <= sfp$indel$max.bulk.alt & bulk.dp >= sfp$indel$min.bulk.dp &
        !is.na(bulk.af) & bulk.af <= sfp$indel$max.bulk.af &
        !is.na(bulk.binom.prob) & bulk.binom.prob <= sfp$indel$max.bulk.binom.prob &
        (is.na(balt.lowmq) | balt.lowmq <= sfp$indel$max.bulk.alt) & bulk.gt == '0/0')) &
    talt >= 2 & dbsnp == '.' & training.site == FALSE & (is.na(phased.gt) | phased.gt == '')]

# ---- resampled training sites (gatk_resample_training_sites) ----
gatk[, resampled.training.site := NA]
resampling <- list()
for (mt in c('snv', 'indel')) {
    aux <- scantk:::resample_germline(sites=gatk[somatic.candidate == TRUE & muttype == mt],
        hsnps=gatk[training.site == TRUE & muttype == mt], M=20, seed=0)
    gatk[training.site == TRUE & muttype == mt, resampled.training.site := aux$selection$keep]
    resampling[[mt]] <- aux
}
gatk[is.na(resampled.training.site), resampled.training.site := FALSE]

# ---- FDR (compute_fdr_prior_data and compute_fdr, mode='new') ----
fdr.prior.data <- setNames(lapply(c('snv', 'indel'), function(mt) {
    s <- sfp[[mt]]
    cand <- gatk[muttype == mt & somatic.candidate == TRUE & scalt >= s$min.sc.alt & dp >= s$min.sc.dp, .(af, dp)]
    hets <- gatk[muttype == mt & training.site == TRUE & scalt >= s$min.sc.alt & dp >= s$min.sc.dp & bulk.dp >= s$min.bulk.dp, .(af, dp)]
    compute_fdr_prior_data_for_candidates(candidates=cand, hsnps=hets, random.seed=0, quiet=TRUE, legacy=FALSE)
}), c('snv', 'indel'))
for (mt in c('snv', 'indel')) {
    gatk[muttype == mt, c('nt', 'na') := estimate_fdr_priors(dp=dp, af=af, prior.data=fdr.prior.data[[mt]], use.ghet.loo=FALSE)]
    gatk[muttype == mt & training.site == TRUE & scalt >= sfp[[mt]]$min.sc.alt, c('nt', 'na') :=
        estimate_fdr_priors(dp=dp, af=af, prior.data=fdr.prior.data[[mt]], use.ghet.loo=TRUE)]
}
gatk[, c('lysis.fdr', 'mda.fdr') := list(lysis.pv*na / (lysis.pv*na + lysis.beta*nt), mda.pv*na / (mda.pv*na + mda.beta*nt))]

# ---- calls (call_mutations) ----
suppress.shared.indels <- max(gatk$unique.donors, na.rm=TRUE) == 1
suppress.all.indels <- max(gatk$unique.cells, na.rm=TRUE) <= 2
gatk[, pass := somatic.candidate & static.filter == TRUE &
    (muttype == 'snv' | (!suppress.all.indels & (!suppress.shared.indels | unique.cells == 1))) &
    lysis.fdr <= target.fdr & mda.fdr <= target.fdr]
gatk[training.site == TRUE, training.pass := (lg(cigar.id.test) & lg(cigar.hs.test) & lg(dp.test) & lg(abc.test) &
    lg(min.sc.alt.test)) & lysis.fdr <= target.fdr & mda.fdr <= target.fdr]

# ---- burdens (compute_mutburden, autosomes) ----
x <- new('scantk'); x@genome.string <- opt$genome
gbp <- scantk:::get_gbp_by_genome(x)
autos <- chroms[auto]
mutburden <- setNames(lapply(c('snv', 'indel'), function(mt) {
    r <- scantk:::compute_mutburden_helper(
        germline=gatk[chr %in% autos & resampled.training.site == TRUE & muttype == mt, .(dp, bulk.dp, training.pass)],
        somatic=gatk[chr %in% autos & pass == TRUE & muttype == mt, .(dp, bulk.dp, pass)],
        sfp=sfp[[mt]], dptab=dptab, copy.number=2, dna.content.gbp=gbp)
    list(pre.genotyping.burden=fdr.prior.data[[mt]]$burden[2], autosome.chroms=autos, autosomal=r)
}), c('snv', 'indel'))

# ---- outputs ----
pre <- opt$out
fwrite(gatk[pass == TRUE], paste0(pre, '.calls.tsv'), sep='\t', na='NA')
bt <- rbindlist(lapply(c('snv', 'indel'), function(mt) {
    a <- mutburden[[mt]]$autosomal
    cbind(data.table(muttype=mt, quantile=c('q1', 'q2-3', 'q4')), as.data.table(a))
}))
fwrite(bt, paste0(pre, '.burden.tsv'), sep='\t', na='NA')
summ <- rbindlist(lapply(c('snv', 'indel'), function(mt) data.table(
    cell=opt$cell, muttype=mt, chromosomes=length(chroms), sites=gatk[muttype == mt, .N],
    training=gatk[muttype == mt & training.site == TRUE, .N],
    resampled.training=gatk[muttype == mt & resampled.training.site == TRUE, .N],
    candidates=gatk[muttype == mt & somatic.candidate == TRUE, .N],
    pass=gatk[muttype == mt & pass == TRUE, .N],
    training.pass.frac=gatk[muttype == mt & resampled.training.site == TRUE, mean(training.pass, na.rm=TRUE)],
    pre.genotyping.burden=mutburden[[mt]]$pre.genotyping.burden,
    burden=mutburden[[mt]]$autosomal$burden[1],
    burden.reason=mutburden[[mt]]$autosomal$reason[1])))
fwrite(summ, paste0(pre, '.summary.tsv'), sep='\t', na='NA')
# the columns this step adds (or recomputes: csf.test, mda.indel.artifact.test), keyed by site
gcols <- c('chr', 'pos', 'refnt', 'altnt', 'talt', 'run.unique.cells', 'unique.cells', 'unique.donors',
    intersect(c('nalleles', 'unique.bulks', 'max.out', 'sum.out', 'sum.bulk', 'mutsig'), names(gatk)),
    'csf.test', 'mda.indel.artifact.test', 'static.filter', 'somatic.candidate', 'resampled.training.site',
    'nt', 'na', 'lysis.fdr', 'mda.fdr', 'pass', 'training.pass')
fwrite(gatk[, ..gcols], paste0(pre, '.table.tsv.gz'), sep='\t', na='NA', quote=FALSE, compress='gzip')
# resampling: per-site selections are in resampled.training.site; keep the rest
saveRDS(list(fdr.prior.data=fdr.prior.data, mutburden=mutburden, sfp=sfp, dptab=dptab,
    resampling=lapply(resampling, function(r) r[setdiff(names(r), 'selection')])), paste0(pre, '.objects.rds'))
cat(sprintf('genome-wide step %s: %d chromosomes, %d sites; SNV %d candidates, %d pass; indel %d candidates, %d pass; %.1f s\n',
    opt$cell, length(chroms), nrow(gatk), summ$candidates[1], summ$pass[1], summ$candidates[2], summ$pass[2],
    as.numeric(difftime(Sys.time(), t0, units='secs'))), file=stderr())
