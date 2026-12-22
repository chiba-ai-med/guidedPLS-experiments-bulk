# Shared libraries (one sequenced library split by genome into At and Pj
# reads) and the use of sample correspondence.
#  (a) counts from the original input headers (collaborator files, read-only;
#      only names are read), (b) from the preprocessed data, (c) from the
#      stored LORO results (held-out unit, in_At / in_Pj, n_At / n_Pj)
#  (d) LORO code: subset_data() of src/revision_loro.R removes a shared unit
#      from BOTH species (applied to every unit)
#  (e) no method uses the sample correspondence: Pj sample IDs renamed (no ID
#      shared with At any more) and Pj samples put in reverse order; every
#      method of fit_all() refitted -> loadings (up to sign) and FS / CFC
#      compared with the original fit
# Runs in docker://ghcr.io/rikenbit/guidedpls:e6c1678 (base R + revision code).
# Usage: Rscript src/final_v131/17_shared_libraries.R {outdir}
source("src/verify_v131/verify_lib.R")
source("src/final_v131/final_lib.R")
outdir <- commandArgs(TRUE)[1]
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
EXPECTED <- data.frame(sample=c("parasitism1", "grafting"), At_only=c(19L, 4L),
    Pj_only=c(12L, 4L), shared=c(26L, 32L))
cnt <- function(a, p, src, s) data.frame(sample=s, source=src, n_At=length(a), n_Pj=length(p),
    At_only=length(setdiff(a, p)), Pj_only=length(setdiff(p, a)), shared=length(intersect(a, p)))
hdr <- function(f, sep) make.names(gsub('"', "", strsplit(readLines(f, n=1), sep, fixed=TRUE)[[1]]))[-1]
checks <- list()
chk <- function(what, ok, detail=""){
    checks[[length(checks) + 1]] <<- data.frame(check=what, pass=isTRUE(ok), detail=detail)
    cat(sprintf("[%s] %s %s\n", if(isTRUE(ok)) "PASS" else "FAIL", what, detail)) }

counts <- list(); members <- list(); inv <- list()
for(s in EXPECTED$sample){
    d <- new.env(); load(paste0("data/", s, ".RData"), envir=d); d <- as.list(d)
    a <- colnames(d$X_At); p <- colnames(d$X_Pj)
    # (a) original input headers
    if(s == "parasitism1"){
        ra <- hdr("data/naist/filtered_At_tpm.csv", ","); rp <- hdr("data/naist/filtered_Pj_tpm.csv", ",")
    }else{   # same experiment selection as src/preprocess_grafting.R
        ra <- grep("Gra00at|Gra0[1-7]bo|Gra14bo", hdr("data/naist/Kurotani2020_Datta/At_TPM_Kurotani2020.txt", "\t"), value=TRUE)
        rp <- grep("Gra00pj|Gra0[1-7]bo|Gra14bo", hdr("data/naist/Kurotani2020_Datta/Pj-pep_TPM_Kurotani2020.txt", "\t"), value=TRUE)
    }
    counts[[length(counts) + 1]] <- cnt(ra, rp, "original input headers", s)
    counts[[length(counts) + 1]] <- cnt(a, p, "preprocessed data (data/*.RData)", s)
    chk(paste(s, ": input headers = preprocessed sample IDs"), setequal(ra, a) && setequal(rp, p))
    # (c) stored LORO results
    lm <- read_csv_q(sprintf("output/%s/revision/loro/loro_metrics.csv", s))
    u <- unique(lm[, c("held_out", "in_At", "in_Pj", "n_At", "n_Pj")])
    chk(paste(s, ": one row per held-out unit"), !anyDuplicated(u$held_out))
    la <- u$held_out[u$in_At]; lp <- u$held_out[u$in_Pj]
    counts[[length(counts) + 1]] <- cnt(la, lp, "LORO held-out units (stored loro_metrics.csv)", s)
    exp_nA <- length(a) - u$in_At; exp_nP <- length(p) - u$in_Pj
    chk(paste(s, ": every LORO fit drops the unit from each species that contains it"),
        all(u$n_At == exp_nA) && all(u$n_Pj == exp_nP))
    chk(paste(s, ": shared units removed from both species in the same fit"),
        all(u$n_At[u$in_At & u$in_Pj] == length(a) - 1 & u$n_Pj[u$in_At & u$in_Pj] == length(p) - 1),
        sprintf("%d shared units", sum(u$in_At & u$in_Pj)))
    # (d) the LORO code itself
    lt <- parse("src/revision_loro.R", keep.source=FALSE)
    sd <- Filter(function(e) is.call(e) && identical(e[[1]], as.name("<-")) &&
        identical(e[[2]], as.name("subset_data")), as.list(lt))
    stopifnot(length(sd) == 1); subset_data <- eval(sd[[1]][[3]])
    ok <- all(sapply(union(a, p), function(x){ e <- subset_data(d, x)
        ncol(e$X_At) == length(a) - (x %in% a) && ncol(e$X_Pj) == length(p) - (x %in% p) &&
        !(x %in% colnames(e$X_At)) && !(x %in% colnames(e$X_Pj)) &&
        ncol(e$counts_At) == ncol(e$X_At) && ncol(e$counts_Pj) == ncol(e$X_Pj) &&
        nrow(e$Y_At_all) == ncol(e$X_At) && nrow(e$Y_Pj_all) == ncol(e$X_Pj) &&
        ncol(e$scaled_X_At_RBH) == ncol(e$X_At) && ncol(e$scaled_X_Pj_RBH) == ncol(e$X_Pj) }))
    chk(paste(s, ": revision_loro.R subset_data() removes each unit from X, counts, Y, RBH of both species"), ok)
    members[[s]] <- data.frame(sample=s, library=sort(union(a, p)),
        in_At=sort(union(a, p)) %in% a, in_Pj=sort(union(a, p)) %in% p)
    # (e) invariance to the sample correspondence
    idx_at <- deg_condition_index(s, "at", list2env(d)); idx_pj <- deg_condition_index(s, "pj", list2env(d))
    L0 <- fit_all(d, k=4, idx_at=idx_at, idx_pj=idx_pj)
    d2 <- d; o <- rev(seq_along(p)); newid <- paste0("PjOnly_", seq_along(p))
    for(nm in c("X_Pj", "scaled_X_Pj", "X_Pj_RBH", "scaled_X_Pj_RBH", "counts_Pj")){
        d2[[nm]] <- d[[nm]][, o]; colnames(d2[[nm]]) <- newid }
    for(nm in grep("^Y_Pj_", names(d), value=TRUE)){ d2[[nm]] <- d[[nm]][o, , drop=FALSE]; rownames(d2[[nm]]) <- newid }
    stopifnot(length(intersect(colnames(d2$X_At), colnames(d2$X_Pj))) == 0)
    L1 <- fit_all(d2, k=4, idx_at=idx_at, idx_pj=deg_condition_index(s, "pj", list2env(d2)))
    ds <- readRDS(file.path("output/verify_v131/deg_sets", paste0(s, ".rds")))
    dup <- duplicate_groups(idx_at, length(a)); if(length(dup) == length(ds$conditions)) dup <- NULL
    m0 <- evaluate_all(L0, ds$at, ds$pj, rownames(d$scaled_X_At), rownames(d$scaled_X_Pj), dup)$metrics
    m1 <- evaluate_all(L1, ds$at, ds$pj, rownames(d$scaled_X_At), rownames(d$scaled_X_Pj), dup)$metrics
    for(m in names(L0)) for(sp in c("At", "Pj")){
        W0 <- L0[[m]][[sp]]; W1 <- L1[[m]][[sp]]
        dev <- max(sapply(seq_len(ncol(W0)), function(j) min(max(abs(W0[, j] - W1[, j])), max(abs(W0[, j] + W1[, j])))))
        r0 <- m0[m0$method == m, ]; r1 <- m1[m1$method == m, ]
        inv[[length(inv) + 1]] <- data.frame(sample=s, method=m, species=sp, k=ncol(W0),
            max_abs_loading_diff_up_to_sign=dev,
            same_FS_CFC=isTRUE(all.equal(r0[, c("FS", "CFC_index", "CFC_set")], r1[, c("FS", "CFC_index", "CFC_set")], tolerance=1e-12)) &&
                identical(r0$best_At, r1$best_At) && identical(r0$best_Pj, r1$best_Pj))
    }
}
counts <- do.call(rbind, counts); members <- do.call(rbind, members); inv <- do.call(rbind, inv)
for(s in EXPECTED$sample){
    x <- counts[counts$sample == s, ]; e <- EXPECTED[EXPECTED$sample == s, ]
    chk(paste(s, ": At only / Pj only / shared =", e$At_only, "/", e$Pj_only, "/", e$shared, "in all 3 sources"),
        all(x$At_only == e$At_only & x$Pj_only == e$Pj_only & x$shared == e$shared))
}
# null-space components of guided_pca_all are arbitrary (not used in any figure)
core <- inv$method != "guided_pca_all"
chk("no method uses the sample correspondence: loadings unchanged (|diff| < 1e-8, up to sign)",
    all(inv$max_abs_loading_diff_up_to_sign[core] < 1e-8),
    sprintf("max %.1e over %d method x species x data set", max(inv$max_abs_loading_diff_up_to_sign[core]), sum(core)))
chk("no method uses the sample correspondence: FS / CFC / best conditions unchanged", all(inv$same_FS_CFC[core]))
write.csv(counts, file.path(FINAL_OUT, "tables", "shared_libraries.csv"), row.names=FALSE)
write.csv(members, file.path(FINAL_OUT, "tables", "shared_library_membership.csv"), row.names=FALSE)
write.csv(inv, file.path(outdir, "sample_correspondence_invariance.csv"), row.names=FALSE)
checks <- do.call(rbind, checks)
write.csv(checks, file.path(outdir, "shared_library_checks.csv"), row.names=FALSE)
print(counts); print(inv[!core | inv$max_abs_loading_diff_up_to_sign > 1e-10, ])
cat(sum(checks$pass), "/", nrow(checks), "shared-library checks passed\n")
if(!all(checks$pass)) quit(status=1)
