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
            snakemake@input['inttab'],
            snakemake@input['config'],
            snakemake@params['sc_sample'],
            snakemake@params['chrom'],
            snakemake@output['rda'],
            snakemake@params['method'],
            snakemake@params['likelihood'],
            snakemake@params['kernel'],
            snakemake@params['n_tiles'],
            snakemake@params['tile_size'],
            snakemake@params['samples_per_step'],
            snakemake@params['refine_steps'],
            snakemake@params['gradient_search'],
            snakemake@params['gradient_runs'],
            n_cores=snakemake@threads
        ))
        ret
    }
    cat('Got command line arguments from snakemake:\n')
    print(commandArgs())
}

args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 15) {
    stop(paste("usage: abmodel_scatter_chrom_tiled_script.R integrated_table.tab.bgz config.yaml sc_sample_id",
        "chromosome out.rda method likelihood kernel n.tiles tile.size samples.per.step refine.steps",
        "gradient.search gradient.runs n.cores"))
}

int.tab.bgz <- args[1]
config.yaml <- args[2]
sc.sample <- args[3]
chrom <- args[4]
out.rda <- args[5]
method <- args[6]
likelihood <- args[7]
kernel <- args[8]
n.tiles <- as.integer(args[9])
tile.size <- as.integer(args[10])
samples.per.step <- as.integer(args[11])
refine.steps <- as.integer(args[12])
gradient.search <- args[13]
gradient.runs <- as.integer(args[14])   # 0: from gradient.search
if (gradient.runs == 0) gradient.runs <- NULL
n.cores <- as.integer(args[15])

if (file.exists(out.rda))
    stop(paste('output file', out.rda, 'already exists, please delete it first'))

suppressMessages(library(scantk))
suppressMessages(library(future))

cat(future::availableCores(), "cores detected by library(future),", n.cores, "requested by user", "\n")
if (n.cores > 1) plan(multicore, workers=n.cores) else plan(sequential)
options(scantk.threads=n.cores)  # threaded r-scan2 code
s <- make_scan(config.path=config.yaml, single.cell=sc.sample)

# the four settings are given explicitly, so the mode only names a starting point
f <- compute_ab_fits(s, path=int.tab.bgz, chroms=chrom, n.cores=n.cores,
    method=method, likelihood=likelihood, kernel=kernel,
    n.tiles=n.tiles, hsnp.tilesize=tile.size,
    logp.samples.per.step=samples.per.step, refine.n.steps=refine.steps,
    gradient.search=gradient.search, gradient.runs=gradient.runs)

save(f, file=out.rda)

if ('snakemake' %in% ls()) {
    sink()
}
