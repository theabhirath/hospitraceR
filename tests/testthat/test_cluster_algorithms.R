# Tests for the clustering algorithms on a small synthetic alignment: an outgroup and two clades,
# each defined by six shared variants plus one private variant per isolate.

library(ape)

base_seq <- rep(c("a", "c", "g", "t"), length.out = 60)
mutate_at <- function(x, pos) {
    x[pos] <- ifelse(x[pos] == "a", "c", "a")
    x
}
seqs <- list(
    out = base_seq,
    a1 = mutate_at(base_seq, c(1:6, 20)),
    a2 = mutate_at(base_seq, c(1:6, 21)),
    a3 = mutate_at(base_seq, c(1:6, 22)),
    b1 = mutate_at(base_seq, c(7:12, 30)),
    b2 = mutate_at(base_seq, c(7:12, 31)),
    b3 = mutate_at(base_seq, c(7:12, 32))
)
dna_aln <- as.DNAbin(do.call(rbind, seqs))
seq2pt <- setNames(paste0("p", 0:6), names(seqs))
dates <- setNames(c(0, 1, 5, 9, 2, 6, 10), names(seqs))
# each clade's earliest isolate is admission-positive
adm_seqs <- c("a1", "b1")

snp_dist <- get_snp_dist_matrix(dna_aln)

# The expected partition {out}, {a1, a2, a3}, {b1, b2, b3}, whatever the cluster ids
expect_clade_partition <- function(clusters) {
    expect_true(is.numeric(clusters))
    expect_equal(length(clusters), nrow(dna_aln))
    expect_equal(names(clusters), labels(dna_aln))
    expect_length(unique(clusters[c("a1", "a2", "a3")]), 1)
    expect_length(unique(clusters[c("b1", "b2", "b3")]), 1)
    expect_length(unique(clusters[c("out", "a1", "b1")]), 3)
}

test_that("get_snp_dist_matrix counts pairwise SNP differences", {
    expect_equal(dim(snp_dist), c(7L, 7L))
    expect_equal(snp_dist["a1", "a2"], 2)
    expect_equal(snp_dist["a1", "b1"], 14)
    expect_equal(snp_dist["out", "b3"], 7)
})

test_that("get_tn_clusters_snp_thresh splits the clades at a threshold between them", {
    expect_clade_partition(get_tn_clusters_snp_thresh(snp_dist, 3))
    # a threshold above every distance gives one cluster
    expect_length(unique(get_tn_clusters_snp_thresh(snp_dist, 20)), 1)
})

test_that("get_tn_clusters_sv_index recovers the clades from shared variants", {
    tree <- get_phylo_tree(dna_aln, snp_dist, "pars")
    clusters <- suppressMessages(get_tn_clusters_sv_index(
        dna_aln,
        snp_dist,
        adm_seqs,
        adm_seqs,
        seq2pt,
        dates,
        tree
    ))
    expect_clade_partition(clusters)
})
