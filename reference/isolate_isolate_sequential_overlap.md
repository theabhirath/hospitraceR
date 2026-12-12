# Calculate isolate-isolate sequential overlap

For every ordered pair of isolates, counts the days on which the
recipient was at a location the donor had occupied on a strictly earlier
day, capturing potential indirect transmission via a shared location.
The donor's occupancy counts from the donor's previous surveillance date
(the location may stay contaminated after the donor leaves), but the
recipient's days count only from its last known negative screen (less
`grace_days`), as in
[`isolate_isolate_overlap()`](https://theabhirath.github.io/hospitraceR/reference/isolate_isolate_overlap.md).

This is a pure pair-level count: pairs that were also concurrently
co-located are not zeroed here. Whether a recipient's acquisition
already has a same-time explanation is a property of the recipient and
its whole cluster, not of one pair, so that exclusion is applied at the
cluster level (see
[`cluster_overlap_perm_test()`](https://theabhirath.github.io/hospitraceR/reference/cluster_overlap_perm_test.md)).

## Usage

``` r
isolate_isolate_sequential_overlap(isolate_lookup, trace_mat, grace_days = 3L)
```

## Arguments

- isolate_lookup:

  A lookup table for isolates and their cluster assignments with other
  relevant epidemiological information. See
  [`get_isolate_lookup()`](https://theabhirath.github.io/hospitraceR/reference/get_isolate_lookup.md).

- trace_mat:

  A patient-by-date matrix of location occupancy (patients in rows,
  dates in columns); a positive value marks a patient's location on a
  given day.

- grace_days:

  Days before the recipient's last negative screen that still count,
  allowing for a recent colonization the screen did not yet detect.

## Value

A data frame with columns `iso_donor`, `iso_recipient` and
`overlap_days`.
