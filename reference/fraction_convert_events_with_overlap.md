# Calculate the fraction of convert events with overlap

Reduces the cluster-level overlaps to, for each cluster, the fraction of
convert events that have an overlap explanation.

A convert event is counted **per patient**: one patient's acquisition
within one cluster. A convert isolate is one where (1) the patient has
no admission-positive isolates, and (2) the patient had a prior negative
surveillance before this positive isolate. Criterion (2) is taken from
the `prev_surv_neg` flag in the lookup (see
[`get_isolate_lookup()`](https://theabhirath.github.io/hospitraceR/reference/get_isolate_lookup.md)):
TRUE only when a surveillance exists before the isolate date and none of
those prior surveillances were positive. Checking the previous
surveillance date alone is not enough, since that prior surveillance may
itself have been positive (meaning the patient was already colonized
rather than converting). A patient with several convert isolates in a
cluster (e.g. two genomes from one culture) is still one convert event,
so sequencing depth does not weight the count; the event has an overlap
explanation when any of those isolates does. Per cluster, a patient
whose isolates fall in two clusters appears in both; for totals across
clusters use
[`pooled_convert_overlap()`](https://theabhirath.github.io/hospitraceR/reference/pooled_convert_overlap.md),
which counts each patient once. The per-cluster fraction is
`convert_events_with_overlap / convert_events`. Convert isolates whose
`overlap` is `NA` in `cluster_overlap_df` were excluded from the
evaluation; a patient all of whose convert isolates are `NA` is left out
of both counts.

The per-cluster counts that make up each fraction are also returned, as
the attributes `n_overlap` (convert events with overlap, the numerator)
and `n_converts` (convert events, the denominator). To pool across
clusters, use
[`pooled_convert_overlap()`](https://theabhirath.github.io/hospitraceR/reference/pooled_convert_overlap.md)
rather than averaging the per-cluster fractions (which would ignore how
many convert events each cluster contributes) or summing these counts
(which would count a patient spanning two clusters twice).

## Usage

``` r
fraction_convert_events_with_overlap(cluster_overlap_df, isolate_lookup)
```

## Arguments

- cluster_overlap_df:

  A data frame of per-isolate cluster overlap, from
  [`cluster_isolate_overlap()`](https://theabhirath.github.io/hospitraceR/reference/cluster_isolate_overlap.md).

- isolate_lookup:

  A lookup table for isolates and their cluster assignments with other
  relevant epidemiological information. See
  [`get_isolate_lookup()`](https://theabhirath.github.io/hospitraceR/reference/get_isolate_lookup.md).

## Value

A named numeric vector with the fraction of convert events (patients)
with overlap for each cluster (`NA` for clusters with no convert
events), carrying the per-cluster `n_overlap` and `n_converts` counts as
attributes.
