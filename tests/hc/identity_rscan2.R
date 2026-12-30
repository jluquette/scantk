# Manual identity check (needs R with r-scan2 installed; not run by make):
#   scantk hc-score ... --hex -o SCORE.tsv.gz --fit-out FIT.tsv
#   Rscript tests/hc/identity_rscan2.R SITES.tsv.gz CELL.cig BULK.cig SCORE.tsv.gz FIT.tsv
# Recomputes everything hc-score writes with r-scan2's own functions (abmodel_fit_gradient,
# infer_gp_kalman, compute_pvs_and_betas, cigar_emp_score, quantile, compute_static_filters'
# expressions with the pipeline defaults) and requires bit-identical results.
suppressPackageStartupMessages({ library(scantk); library(data.table) })
a <- commandArgs(TRUE)
options(scantk.threads=8L)
sites <- fread(cmd=paste('gzip -dc', a[1]), sep='\t', na.strings='NA', colClasses=list(character=c('#chr', 'phased.gt', 'dbsnp', 'sc.gt', 'bulk.gt')))
setnames(sites, '#chr', 'chr')
sites[, training.site := as.logical(training.site)]
cc <- fread(a[2]); setnames(cc, '#chr', 'chr'); cc[, chr := as.character(chr)]
bc <- fread(a[3]); setnames(bc, '#chr', 'chr'); bc[, chr := as.character(chr)]
# hc-score --hex: every value as a C hex float, which as.numeric() reads exactly
mine <- fread(cmd=paste('gzip -dc', a[4]), sep='\t', na.strings='NA', colClasses='character')
fitc <- fread(a[5], colClasses='character')
hexcols <- function(d) { for (cl in names(d)) if (any(grepl('^-?0x', d[[cl]]))) set(d, j=cl, value=suppressWarnings(as.numeric(d[[cl]]))); d }
mine <- hexcols(mine); fitc <- hexcols(fitc)

sites[, dp := scref + scalt]; sites[, af := scalt / dp]
sites[, c('bulk.dp', 'bulk.af') := list(bref + balt, balt / (bref + balt))]
sites[, bulk.binom.prob := pbinom(q=balt, size=bulk.dp, prob=1/2)]
sites[, c('phased.hap1', 'phased.hap2') := list(ifelse(phased.gt == '0|1', scref, scalt), ifelse(phased.gt == '0|1', scalt, scref))]

hsnps <- sites[training.site == TRUE & muttype == 'snv']
t0 <- proc.time()
fit <- scantk:::abmodel_fit_gradient(hsnps, likelihood='kalman', kernel='matern52', search='thorough', seed=1, n.threads=8L)$fit
cat(sprintf('r-scan2 fit: %.1f s\n', (proc.time() - t0)[['elapsed']]))
ab <- scantk:::infer_gp_kalman(ssnvs=sites, fit=fit, hsnps=hsnps)
sites[, c('gp.mu', 'gp.sd') := list(ab[, 1], ab[, 2])]
sites[, ab := 1/(1+exp(-gp.mu))]
pvb <- scantk:::compute_pvs_and_betas(sites$scalt, sites$dp, scantk:::match_ab(af=sites$af, gp.mu=sites$gp.mu), sites$gp.sd, verbose=FALSE)
sites[, names(pvb) := pvb]

sites[cc, on=.(chr, pos), c('M.cigars', 'ID.cigars', 'HS.cigars', 'other.cigars', 'dp.cigars') :=
    list(i.M.cigars, i.ID.cigars, i.HS.cigars, i.other.cigars, i.dp.cigars)]
sites[bc, on=.(chr, pos), c('M.cigars.bulk', 'ID.cigars.bulk', 'HS.cigars.bulk', 'other.cigars.bulk', 'dp.cigars.bulk') :=
    list(i.M.cigars, i.ID.cigars, i.HS.cigars, i.other.cigars, i.dp.cigars)]
scantk:::compute_cigar_scores(sites)
q <- list()
for (mt in c('snv', 'indel')) {
    null <- sites[muttype == mt & training.site == TRUE]
    test <- sites[muttype == mt]
    sites[muttype == mt, id.score := scantk:::cigar_emp_score(training=null, test=test, which='id', legacy=FALSE, quiet=TRUE)]
    sites[muttype == mt, hs.score := scantk:::cigar_emp_score(training=null, test=test, which='hs', legacy=FALSE, quiet=TRUE)]
    null <- sites[muttype == mt & training.site == TRUE]
    q[[mt]] <- c(id=unname(quantile(null$id.score, prob=0.05, na.rm=TRUE)), hs=unname(quantile(null$hs.score, prob=0.05, na.rm=TRUE)))
}

same <- function(x, y) identical(as.numeric(x), as.numeric(y))
cat('fit a b c d logp identical:', same(unlist(fit[, c('a', 'b', 'c', 'd', 'logp')]), unlist(fitc[, .(a, b, c, d, logp)])), '\n')
cat('quantiles identical:', same(c(q$snv, q$indel), unlist(fitc[, .(snv.id.score.q, snv.hs.score.q, indel.id.score.q, indel.hs.score.q)])), '\n')
cols <- c('dp', 'af', 'bulk.dp', 'bulk.af', 'bulk.binom.prob', 'ab', 'gp.mu', 'gp.sd', 'abc.pv', 'lysis.pv', 'lysis.beta',
          'mda.pv', 'mda.beta', 'dp.cigars', 'dp.cigars.bulk', 'id.score', 'hs.score')
bad <- 0
for (cl in cols) {
    ok <- same(sites[[cl]], mine[[cl]])
    if (!ok) {
        bad <- bad + 1
        d <- which(!(sites[[cl]] == mine[[cl]] | (is.na(sites[[cl]]) & is.na(mine[[cl]]))) | xor(is.na(sites[[cl]]), is.na(mine[[cl]])))
        cat(sprintf('%-16s DIFFERS at %d rows, max abs diff %g\n', cl, length(d), max(abs(sites[[cl]] - mine[[cl]]), na.rm=TRUE)))
    } else cat(sprintf('%-16s identical (%d rows)\n', cl, nrow(sites)))
}
cat(if (bad == 0) 'IDENTICAL\n' else 'DIFFERENT\n')
# compute_static_filters(mode='new') with the pipeline defaults, no panel, PTA
sfp <- list(snv=list(min.sc.alt=2, min.sc.dp=6, max.bulk.alt=0, max.bulk.af=1, max.bulk.binom.prob=1, min.bulk.dp=11, exclude.dbsnp=TRUE),
            indel=list(min.sc.alt=2, min.sc.dp=10, max.bulk.alt=0, max.bulk.af=1, max.bulk.binom.prob=1, min.bulk.dp=11, exclude.dbsnp=TRUE))
tests <- c("cigar.id.test", "cigar.hs.test", "lowmq.test", "dp.test", "abc.test", "min.sc.alt.test", "max.bulk.alt.test",
           "max.bulk.af.test", "max.bulk.binom.prob.test", "dbsnp.test")
for (mt in c('snv', 'indel')) {
    s <- sfp[[mt]]
    sites[muttype == mt, (tests) := list(id.score >= q[[mt]][['id']], hs.score >= q[[mt]][['hs']],
        is.na(balt.lowmq) | balt.lowmq <= s$max.bulk.alt, dp >= s$min.sc.dp & bulk.dp >= s$min.bulk.dp,
        abc.pv > 0.05, scalt >= s$min.sc.alt, balt <= s$max.bulk.alt,
        is.na(s$max.bulk.af) | bulk.af <= s$max.bulk.af, is.na(s$max.bulk.binom.prob) | bulk.binom.prob <= s$max.bulk.binom.prob,
        !s$exclude.dbsnp | dbsnp == '.')]
}
tbad <- 0
for (tt in tests) {
    ok <- identical(as.character(sites[[tt]]), ifelse(mine[[tt]] == 'NA', NA_character_, mine[[tt]]))
    if (!ok) { tbad <- tbad + 1; cat(tt, 'DIFFERS\n') }
}
cat(sprintf('static filter tests: %s (%d columns)\n', if (tbad == 0) 'IDENTICAL' else 'DIFFERENT', length(tests)))
