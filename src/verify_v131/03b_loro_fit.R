# Step 3b (GHCR guidedPLS 1.3.1 image): LORO refits of the 4 target methods,
# old code (re-run) and v1.3.1, evaluated with the cached fold-wise DEG sets.
# Same unit definition / order / chunking as src/revision_loro.R.
# Usage: Rscript src/verify_v131/03b_loro_fit.R {sample} {chunk} {n_chunks} {degdir} {outdir}
source("src/verify_v131/verify_lib.R")
args <- commandArgs(TRUE); sample <- args[1]; chunk <- as.integer(args[2])
n_chunks <- as.integer(args[3]); degdir <- args[4]; outdir <- args[5]
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
ex <- parse("src/revision_loro.R", keep.source=FALSE)
hit <- Filter(function(e) is.call(e) && identical(e[[1]], as.name("<-")) &&
    identical(e[[2]], as.name("subset_data")), as.list(ex))
stopifnot(length(hit) == 1); subset_data <- eval(hit[[1]][[3]])
d0 <- new.env(); load(paste0("data/", sample, ".RData"), envir=d0); d0 <- as.list(d0)
units <- sort(unique(c(colnames(d0$X_At), colnames(d0$X_Pj))))
my_units <- units[seq_along(units) %% n_chunks == (chunk %% n_chunks)]
conds <- d0$deg_conditions
targets <- c("guided_pls", "guided_pls_classnorm", "aggpca", "aggpca_ls")
fit4 <- function(X1, X2, Y1, Y2, new){
    if(new) list(
        guided_pls=fit_guided_pls_v131(X1, X2, Y1, Y2, 4),
        guided_pls_classnorm=fit_guided_pls_v131(X1, X2, Y1, Y2, 4, normalize=TRUE),
        aggpca=fit_aggpca_v131(X1, X2, Y1, Y2, 4, "unit"),
        aggpca_ls=fit_aggpca_v131(X1, X2, Y1, Y2, 4, "ls"))
    else list(
        guided_pls=fit_guided_pls(X1, X2, Y1, Y2, 4),
        guided_pls_classnorm=fit_guided_pls(X1, X2, Y1, Y2, 4, normalize=TRUE),
        aggpca=fit_aggpca(X1, X2, Y1, Y2, 4, "unit"),
        aggpca_ls=fit_aggpca(X1, X2, Y1, Y2, 4, "ls"))
}
met <- list(); num <- list(); dg <- list(); ts <- list(); cats <- list()
for(u in my_units){
    e <- subset_data(d0, u); ee <- list2env(e)
    dc <- readRDS(file.path(degdir, paste0(u, ".rds")))
    idx_at <- deg_condition_index(sample, "at", ee)
    idx_pj <- deg_condition_index(sample, "pj", ee)
    stopifnot(identical(idx_at, dc$idx_at), identical(idx_pj, dc$idx_pj))
    deg_at <- dc$deg_at; deg_pj <- dc$deg_pj
    dup <- duplicate_groups(idx_at, ncol(e$scaled_X_At))
    if(length(dup) == length(conds)) dup <- NULL
    X1 <- e$scaled_X_At; X2 <- e$scaled_X_Pj; Y1 <- e$Y_At_all; Y2 <- e$Y_Pj_all
    g1 <- rownames(X1); g2 <- rownames(X2)
    O <- fit4(X1, X2, Y1, Y2, FALSE); N <- fit4(X1, X2, Y1, Y2, TRUE)
    nm <- function(W, g){ rownames(W) <- g; W }
    for(which in c("oldrerun", "v131")){
        F <- if(which == "oldrerun") O else N
        L <- lapply(F, function(f) list(At=nm(f$W1, g1), Pj=nm(f$W2, g2)))
        ev <- evaluate_all(L, deg_at, deg_pj, g1, g2, dup_groups=dup)$metrics
        met[[length(met) + 1]] <- cbind(version=which, sample=sample, held_out=u,
            in_At=u %in% colnames(d0$X_At), in_Pj=u %in% colnames(d0$X_Pj),
            n_At=ncol(e$X_At), n_Pj=ncol(e$X_Pj), ev)
    }
    for(m in targets){
        if(grepl("^guided", m)){
            r <- cmp_factor(O[[m]]$W1, O[[m]]$W2, O[[m]]$d, N[[m]]$W1, N[[m]]$W2, N[[m]]$d, "W")
        }else{
            r <- cmp_factor(O[[m]]$L1, O[[m]]$L2, O[[m]]$d, N[[m]]$L1, N[[m]]$L2, N[[m]]$d, "L")
            s <- r$signs
            r$num <- rbind(r$num, cbind(what="W", rbind(
                cmp_num(flip(O[[m]]$W1, s), N[[m]]$W1, "W1_signaligned"),
                cmp_num(flip(O[[m]]$W2, s), N[[m]]$W2, "W2_signaligned"),
                cmp_num(O[[m]]$mu1, N[[m]]$mu1, "mu1"), cmp_num(O[[m]]$mu2, N[[m]]$mu2, "mu2"),
                cmp_num(O[[m]]$b1, N[[m]]$b1, "b1"), cmp_num(O[[m]]$b2, N[[m]]$b2, "b2"))))
            ct <- N[[m]]$categories
            cats[[length(cats) + 1]] <- data.frame(sample=sample, held_out=u, method=m,
                k=N[[m]]$k, rank=N[[m]]$rank, n_used=sum(ct$used),
                n_categories=nrow(ct), one_sided=N[[m]]$any_one_sided,
                n_At=paste(ct$n1, collapse=";"), n_Pj=paste(ct$n2, collapse=";"),
                warnings=paste(N[[m]]$warnings, collapse=" | "))
        }
        num[[length(num) + 1]] <- cbind(sample=sample, held_out=u, method=m, r$num)
        dg[[length(dg) + 1]] <- cbind(sample=sample, held_out=u, method=m, r$diag)
        ts[[length(ts) + 1]] <- cbind(sample=sample, held_out=u, method=m, rbind(
            cmp_topsets(nm(O[[m]]$W1, g1), nm(N[[m]]$W1, g1), 200, "At"),
            cmp_topsets(nm(O[[m]]$W2, g2), nm(N[[m]]$W2, g2), 200, "Pj")))
    }
    cat(u, "done\n")
}
w <- function(x, f) write.csv(do.call(rbind, x), file.path(outdir, sprintf("%s_chunk_%d.csv", f, chunk)), row.names=FALSE)
w(met, "metrics"); w(num, "numeric"); w(dg, "order_diag"); w(ts, "topsets"); w(cats, "aggrpca_categories")
