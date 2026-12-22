# wt/wol label fix, step 1: run the corrected src/preprocess_parasitism1.R
# (only the output path is substituted) and compare every saved object with
# the stored data/parasitism1.RData. Expected: everything identical except the
# column names of Y_At_wol / Y_Pj_wol and of Y_At_all / Y_Pj_all.
# The new RData goes to data/final_v131/ (gitignored, collaborator data: not
# distributed); only the comparison table is written to output/.
# Runs in docker://koki/guidedpls-experiments:20230502 (original pipeline).
# Usage: Rscript src/final_v131/16a_wol_preprocess_check.R {rdata_out} {csv_out}
a <- commandArgs(TRUE); rdata_out <- a[1]; csv_out <- a[2]
txt <- readLines("src/preprocess_parasitism1.R")
hit <- grepl('file="data/parasitism1.RData"', txt, fixed=TRUE)
stopifnot(sum(hit) == 1)
txt[hit] <- sub('file="data/parasitism1.RData"', sprintf('file="%s"', rdata_out), txt[hit], fixed=TRUE)
dir.create(dirname(rdata_out), recursive=TRUE, showWarnings=FALSE)
local(eval(parse(text=txt)), envir=new.env())
old <- new.env(); load("data/parasitism1.RData", envir=old)
new <- new.env(); load(rdata_out, envir=new)
stopifnot(setequal(ls(old), ls(new)))
res <- do.call(rbind, lapply(sort(ls(old)), function(nm){
    o <- old[[nm]]; n <- new[[nm]]
    same <- identical(o, n)
    same_values <- same
    if(!same && (is.matrix(o) || is.data.frame(o))){
        oo <- o; nn <- n; colnames(oo) <- colnames(nn) <- NULL
        same_values <- identical(oo, nn)
    }
    data.frame(object=nm, identical=same, identical_ignoring_colnames=same_values,
        colnames_old=if(!same && !is.null(colnames(o))) paste(colnames(o), collapse=";") else "",
        colnames_new=if(!same && !is.null(colnames(n))) paste(colnames(n), collapse=";") else "",
        stringsAsFactors=FALSE)
}))
dir.create(dirname(csv_out), recursive=TRUE, showWarnings=FALSE)
write.csv(res, csv_out, row.names=FALSE)
print(res[!res$identical, ])
changed <- res$object[!res$identical]
stopifnot(setequal(changed, c("Y_At_wol", "Y_Pj_wol", "Y_At_all", "Y_Pj_all")),
    all(res$identical_ignoring_colnames))
stopifnot(identical(colnames(new$Y_At_wol), c("wol", "wt")),
    identical(colnames(new$Y_Pj_wol), c("wol", "non_wol")))
cat(sum(res$identical), "of", nrow(res), "objects identical; the other", length(changed),
    "differ only in column names\n")
