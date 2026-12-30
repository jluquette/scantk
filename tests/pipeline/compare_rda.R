# Compare the objects saved in two .rda files, component by component.
#
#   Rscript compare_rda.R A.rda B.rda [IGNORE ...]
#
# Prints "identical" when every object is identical() (or serializes to the
# same bytes, for objects holding environments). Otherwise prints each
# differing component (S4 slot, list element or data frame column, one level
# down, then the next level for the first differing one) with all.equal()'s
# summary, and exits 1. Components named in IGNORE (e.g. "@config" or
# "$timing") are reported but do not fail the comparison.
args <- commandArgs(trailingOnly = TRUE)
ignore <- args[-(1:2)]
suppressPackageStartupMessages(library(scantk))

load_all <- function(f) { e <- new.env(); load(f, envir = e); lapply(as.list(e), from_scan2) }  # scan2 < 3.0 objects too
a <- load_all(args[1])
b <- load_all(args[2])

parts <- function(x) {
    if (isS4(x)) {
        s <- slotNames(x)
        setNames(lapply(s, function(n) slot(x, n)), paste0("@", s))
    } else if (is.list(x) && !is.null(names(x)) && length(x) > 0) {
        setNames(as.list(x), paste0("$", names(x)))
    } else NULL
}

# identical() compares environments (in model fits, formulas) by address,
# and every load() makes new ones; their serialized bytes hold their contents.
same <- function(x, y) identical(x, y) || identical(serialize(x, NULL), serialize(y, NULL))

bad <- FALSE
report <- function(path, x, y, depth) {
    if (same(x, y)) return(invisible(TRUE))
    px <- parts(x); py <- parts(y)
    if (depth < 3 && !is.null(px) && !is.null(py) && identical(names(px), names(py))) {
        for (n in names(px)) report(paste0(path, n), px[[n]], py[[n]], depth + 1)
        return(invisible(FALSE))
    }
    # Named lists with different keys (one run records a setting the other
    # lacks): compare the common keys, and report each key found in only one.
    if (depth < 3 && !is.null(px) && !is.null(py) && !isS4(x) && !isS4(y)) {
        for (n in union(names(px), names(py))) {
            if (n %in% names(px) && n %in% names(py)) {
                report(paste0(path, n), px[[n]], py[[n]], depth + 1)
            } else {
                ignored <- n %in% ignore
                cat(sprintf("  %s%s%s: only in %s\n", path, n, if (ignored) " (ignored)" else "",
                    if (n %in% names(px)) "the first" else "the second"))
                if (!ignored) bad <<- TRUE
            }
        }
        return(invisible(FALSE))
    }
    last <- sub(".*([@$][^@$]*)$", "\\1", path)
    ignored <- last %in% ignore
    ae <- all.equal(x, y)
    cat(sprintf("  %s%s: %s\n", path, if (ignored) " (ignored)" else "",
        paste(head(if (isTRUE(ae)) "not identical, but all.equal" else ae, 3), collapse = "; ")))
    if (!ignored) bad <<- TRUE
    invisible(FALSE)
}

if (!identical(sort(names(a)), sort(names(b)))) {
    cat("  objects differ:", names(a), "vs", names(b), "\n")
    bad <- TRUE
} else {
    for (n in names(a)) report(n, a[[n]], b[[n]], 0)
}
if (!bad) cat("identical\n")
quit(status = if (bad) 1 else 0)
