# Pooled convert patients with overlap across clusters

The pooled counterpart of
[`fraction_convert_events_with_overlap()`](https://theabhirath.github.io/hospitraceR/reference/fraction_convert_events_with_overlap.md):
the number of convert patients with an overlap explanation (`n_overlap`)
and of convert patients (`n_converts`) over every cluster in
`cluster_overlap_df` together. Each patient counts **once** however many
clusters their convert isolates fall in (e.g. genomes from one culture
split across two clusters), and is explained when any of those isolates
has an overlap explanation. Summing the per-cluster counts of
[`fraction_convert_events_with_overlap()`](https://theabhirath.github.io/hospitraceR/reference/fraction_convert_events_with_overlap.md)
instead would count such a patient once per cluster. As there, a patient
all of whose convert isolates have `NA` overlap (excluded from the
evaluation) is left out of both counts.

## Usage

``` r
pooled_convert_overlap(cluster_overlap_df, isolate_lookup)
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

A named numeric vector with elements `n_overlap` and `n_converts`.
