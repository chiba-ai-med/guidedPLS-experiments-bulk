# Step 7: key-based comparison of stored vs recomputed tables
#   - output/revision/summary_*.csv vs {root}/summary/summary_*.csv (v1.3.1)
#   - metadata raw tables (stored vs old re-run, stored vs v1.3.1)
# Numeric columns: tolerance |a-b| <= 1e-8 + 1e-6 max(|a|,|b|), NA/NaN/Inf
# positions; character / logical columns: exact. Missing, duplicated and
# extra keys are counted.
# Usage: Rscript src/verify_v131/07_compare_tables.R {root=output/verify_v131}
root <- commandArgs(TRUE)[1]
TOL_ABS <- 1e-8; TOL_REL <- 1e-6
cmp_table <- function(old, new, keys, label){
    ko <- do.call(paste, c(old[keys], sep="|")); kn <- do.call(paste, c(new[keys], sep="|"))
    head <- data.frame(table=label, n_old=nrow(old), n_new=nrow(new),
        dup_old=sum(duplicated(ko)), dup_new=sum(duplicated(kn)),
        missing_in_new=sum(!ko %in% kn), extra_in_new=sum(!kn %in% ko),
        columns_equal=identical(sort(names(old)), sort(names(new))))
    common <- intersect(ko[!duplicated(ko)], kn[!duplicated(kn)])
    o <- old[match(common, ko), , drop=FALSE]; n <- new[match(common, kn), , drop=FALSE]
    cols <- setdiff(intersect(names(old), names(new)), keys)
    det <- do.call(rbind, lapply(cols, function(cn){
        a <- o[[cn]]; b <- n[[cn]]
        if(is.numeric(a) && is.numeric(b)){
            nfa <- ifelse(is.nan(a), "NaN", ifelse(is.na(a), "NA", ifelse(is.infinite(a), sign(a) * Inf, "")))
            nfb <- ifelse(is.nan(b), "NaN", ifelse(is.na(b), "NA", ifelse(is.infinite(b), sign(b) * Inf, "")))
            ok <- nfa == "" & nfb == ""
            d <- abs(a[ok] - b[ok]); m <- pmax(abs(a[ok]), abs(b[ok]))
            ex <- d > TOL_ABS + TOL_REL * m
            data.frame(table=label, column=cn, type="numeric", n=length(a),
                n_exact=sum(a[ok] == b[ok]) + sum(!ok & nfa == nfb),
                max_abs=if(any(ok)) max(d) else 0,
                max_rel=if(any(ok)) max(ifelse(m == 0, 0, d / m)) else 0,
                n_exceed=sum(ex), nonfinite_equal=identical(nfa, nfb),
                n_mismatch=sum(ex) + sum(nfa != nfb),
                example=if(any(ex)) paste(common[ok][which(ex)[1]], signif(a[ok][which(ex)[1]], 6),
                    signif(b[ok][which(ex)[1]], 6)) else "")
        }else{
            eq <- as.character(a) == as.character(b) | (is.na(a) & is.na(b))
            eq[is.na(eq)] <- FALSE
            data.frame(table=label, column=cn, type="exact", n=length(a), n_exact=sum(eq),
                max_abs=NA, max_rel=NA, n_exceed=sum(!eq), nonfinite_equal=NA,
                n_mismatch=sum(!eq),
                example=if(any(!eq)) paste(common[which(!eq)[1]], a[which(!eq)[1]], "->", b[which(!eq)[1]]) else "")
        }
    }))
    head$n_cells_mismatch <- sum(det$n_mismatch)
    head$pass <- head$missing_in_new == 0 && head$extra_in_new == 0 && head$dup_old == 0 &&
        head$dup_new == 0 && head$n_cells_mismatch == 0
    list(head=head, det=det)
}
rd <- function(f) read.csv(f, stringsAsFactors=FALSE)
H <- list(); D <- list()
add <- function(r){ H[[length(H) + 1]] <<- r$head; D[[length(D) + 1]] <<- r$det }

# summary tables
sk <- list(summary_full_data=c("sample", "method", "condition_set"),
    summary_loro=c("sample", "condition_set", "method", "metric"),
    summary_loro_paired_difference=c("sample", "condition_set", "comparator", "metric"),
    summary_granularity=c("sample", "scheme", "method", "condition_set"),
    summary_category_contribution=c("sample", "Y_definition", "category"),
    summary_imbalance=c("method"))
for(f in names(sk)) add(cmp_table(rd(sprintf("output/revision/%s.csv", f)),
    rd(sprintf("%s/summary/%s.csv", root, f)), sk[[f]], paste0(f, " [stored vs v131]")))

# metadata raw tables
mk <- list(granularity_metrics=c("sample", "scheme", "method", "condition_set"),
    granularity_spectrum=c("sample", "scheme", "component"),
    category_contribution=c("sample", "Y_definition", "category"),
    imbalance_simulation=c("sample", "replicate", "method"))
for(s in c("parasitism1", "grafting")) for(f in names(mk)){
    sf <- sprintf("output/%s/revision/metadata/%s.csv", s, f)
    if(!file.exists(sf)) next
    for(v in c("oldrerun", "v131"))
        add(cmp_table(rd(sf), rd(sprintf("%s/metadata/%s/%s/%s.csv", root, s, v, f)), mk[[f]],
            sprintf("%s/%s [stored vs %s]", s, f, v)))
}
H <- do.call(rbind, H); D <- do.call(rbind, D)
write.csv(H, file.path(root, "tables_compare_overview.csv"), row.names=FALSE)
write.csv(D, file.path(root, "tables_compare_columns.csv"), row.names=FALSE)
print(H[, c("table", "n_old", "n_new", "missing_in_new", "extra_in_new", "n_cells_mismatch", "pass")], row.names=FALSE)
bad <- D[D$n_mismatch > 0, c("table", "column", "type", "n", "n_mismatch", "max_abs", "example")]
if(nrow(bad)) print(bad, row.names=FALSE)
