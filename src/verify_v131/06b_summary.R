# Step 6b (original pipeline container: needs ggplot2): src/revision_summary.R
# run verbatim on the shadow tree, with only input / output paths substituted
# (checked counts; the substituted script and its diff are saved).
# Tables -> {root}/summary/, figures -> {root}/summary/plot/ (the paper
# figures in plot/revision/ are not touched).
# Usage: Rscript src/verify_v131/06b_summary.R {root=output/verify_v131}
root <- commandArgs(TRUE)[1]
txt <- readLines("src/revision_summary.R")
subst <- function(txt, old, new, n){
    hits <- sum(lengths(regmatches(txt, gregexpr(old, txt, fixed=TRUE))))
    if(hits != n) stop(sprintf("expected %d occurrence(s) of '%s', found %d", n, old, hits))
    gsub(old, new, txt, fixed=TRUE)
}
txt <- subst(txt, 'sprintf("output/%s/revision/%s", s, f)',
    sprintf('sprintf("%s/shadow/%%s/revision/%%s", s, f)', root), 1)
txt <- subst(txt, 'read.csv("output/grafting/revision/metadata/imbalance_simulation.csv")',
    sprintf('read.csv("%s/shadow/grafting/revision/metadata/imbalance_simulation.csv")', root), 1)
n_out <- sum(lengths(regmatches(txt, gregexpr('"output/revision', txt, fixed=TRUE))))
txt <- subst(txt, '"output/revision', sprintf('"%s/summary', root), n_out)
txt <- subst(txt, 'pdir <- "plot/revision"', sprintf('pdir <- "%s/summary/plot"', root), 1)
stopifnot(!any(grepl('"output/revision|"plot/revision|"output/%s/revision', txt)))
f <- file.path(root, "summary", "revision_summary_substituted.R")
dir.create(dirname(f), recursive=TRUE, showWarnings=FALSE)
writeLines(txt, f)
writeLines(capture.output(tools::Rdiff("src/revision_summary.R", f, Log=TRUE)),
    file.path(root, "summary", "revision_summary_substituted.diff.txt"))
eval(parse(f), envir=globalenv())
cat("summary done; output-path substitutions:", n_out, "\n")
