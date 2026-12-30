#!/usr/bin/env Rscript

# detect script being run by snakemake
# if so, make a mock commandArgs function
if ('snakemake' %in% ls()) {
    logfile <- snakemake@log[[1]]
    con <- file(logfile, 'w')
    sink(con, type='output')
    sink(con, type='message')

    commandArgs <- function(...) {
        ret <- unlist(c(
            snakemake@input['integrated_table'],
            snakemake@input['abfits'],
            snakemake@input['bedgz'],
            snakemake@params['sc_sample'],
            snakemake@params['genome'],
            snakemake@output['tab'],
            snakemake@output['tabgz'],
            snakemake@threads,
            snakemake@params['ab_estimator']
        ))
        ret
    }
    cat('Got command line arguments from snakemake:\n')
    print(commandArgs())
}

args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 8 || length(args) > 9) {
    stop("usage: spatial_sens_abmodel.R integrated_table.tab.gz abfits.rda regions.bed.gz singlecell_id genome_string out.tab out.tab.gz n_cores [ab_estimator]")
}

integrated.table.path <- args[1]
abfits.path <- args[2]
bed.path <- args[3]
sc.sample <- args[4]
genome.string <- args[5]
out.tab <- args[6]
out.tab.gz <- args[7]
n.cores <- as.integer(args[8])
# auto: kalman for fits with a Matern kernel, per_site for Gaussian fits
ab.estimator <- if (length(args) == 9) args[9] else 'auto'

for (f in c(out.tab, out.tab.gz))
    if (file.exists(f))
        stop(paste('output file', f, 'already exists, please delete it first'))

suppressMessages(library(scantk))
suppressMessages(library(Rsamtools))
suppressMessages(library(future))
suppressMessages(library(progressr))
plan(multicore, workers=n.cores)
options(scantk.threads=n.cores)  # threaded r-scan2 code
options(scantk.ab.estimator=ab.estimator)
ab.fits <- get(load(abfits.path))

sens.regions <- data.table::fread(bed.path)
colnames(sens.regions) <- c('chr', 'start', 'end')
sens.regions$end <- sens.regions$end - 1

gr.sens.regions <- GenomicRanges::GRanges(seqnames=sens.regions$chr,
    ranges=IRanges::IRanges(start=sens.regions$start, end=sens.regions$end),
    seqinfo=genome_string_to_seqinfo_object(genome.string))

# Don't want that many tiles here; each one causes two extra tabix reads.
grs.for.para <- analysis_set_tiling_for_parallelization_helper(
    regions=GenomicRanges::reduce(gr.sens.regions),
    total.tiles=10)

with_progress({
    handlers(handler_newline())
    abmodel <- compute_spatial_sensitivity_abmodel(
        single.cell.id=sc.sample,
        ab.fits=ab.fits,
        integrated.table.path=integrated.table.path,
        grs.for.sens=gr.sens.regions,
        grs.for.parallelization=grs.for.para)
}, enable=TRUE)

cat("Writing results to", out.tab, "\n")
colnames(abmodel)[1] <- "#chr"
data.table::fwrite(abmodel, file=out.tab, sep="\t", col.names=TRUE)

Rsamtools::bgzip(out.tab, out.tab.gz)
Rsamtools::indexTabix(file=out.tab.gz, format='bed', comment='#')

if ('snakemake' %in% ls()) {
    sink()
}
