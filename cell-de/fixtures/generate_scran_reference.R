# Run from cell-de: Rscript fixtures/generate_scran_reference.R
# Blocked Cohen's d from scran::scoreMarkers, saved so Python tests run without R.
suppressMessages({
    library(scran)
    library(jsonlite)
})

set.seed(7)
n_genes <- 60L
# Unbalanced on purpose: t3 has one selected cell, t4 none.
sizes <- c(t0=120L, t1=90L, t2=150L, t3=40L)
n_selected <- c(t0=10L, t1=45L, t2=60L, t3=1L)
time <- rep(names(sizes), sizes)
selected <- unlist(lapply(names(sizes), function(t) seq_len(sizes[[t]]) <= n_selected[[t]]))
time <- c(time, rep("t4", 50L))
selected <- c(selected, rep(FALSE, 50L))

trend <- c(t0=0.2, t1=0.8, t2=2, t3=3, t4=4)
rate <- matrix(0.5, length(time), n_genes)
rate[, 1] <- trend[time]                        # time trend, no group effect
rate[selected, 2] <- rate[selected, 2] + 3      # marker
rate[selected, 3] <- rate[selected, 3] + 1      # weaker marker
counts <- matrix(rpois(length(rate), rate), nrow(rate))
counts[, n_genes] <- 0                          # never expressed
counts[, 1] <- counts[, 1] + rpois(nrow(counts), 1)  # keep every cell non-empty

lognorm <- t(log1p(counts / rowSums(counts) * 1e4))
group <- ifelse(selected, "selected", "reference")
res <- scoreMarkers(lognorm, group, block=time)

write_json(
    list(
        R_version=as.character(getRversion()),
        scran_version=as.character(packageVersion("scran")),
        counts=counts,
        time=time,
        selected=which(selected) - 1L,
        cohens_d=res[["selected"]]$mean.logFC.cohen
    ),
    "fixtures/scran_reference.json", digits=NA, auto_unbox=TRUE, matrix="rowmajor"
)
