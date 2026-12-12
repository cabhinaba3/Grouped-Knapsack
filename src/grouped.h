#ifndef GKA_SRC_GROUPED_H_
#define GKA_SRC_GROUPED_H_

#include "data_generate.h"
#include "error.h"

// Grouped Knapsack Allocation (Algorithm 1) and its SolveWaterLevel
// subroutine (Algorithm 2), from my_algo.tex.
//
// A group is a metric-grouping cell G_k: a subset of item indices plus a
// representative (v_rep_k, w_rep_k). The representative's only role in the
// algorithm is to rank groups by their representative efficiency ratio
// rho_rep_k = v_rep_k / w_rep_k before the greedy budget pass; the
// water-filling step inside the boundary group works on the group members'
// own w_i, u_i, never on the representative.

struct gka_group {
  const int* items;  // indices of the member items
  int nr_items;
  double v_rep;
  double w_rep;
};

// A grouping built by gka_group_by_ratio_bins. Each groups[k].items points
// into item_buf.
struct gka_groups {
  struct gka_group* groups;
  int nr_groups;
  int* item_buf;
};

void gka_groups_free(struct gka_groups* groups);

// Algorithm 2 (SolveWaterLevel): the level zeta such that
// sum_i w_i * min(u_i, zeta) = c over the given group members, for
// c in [0, sum_i w_i*u_i]. w and u must be restricted to one group's `nr_items`
// members (same convention as the tex's {w_i}_{i in Gm}).
int gka_water_level(const double* w, const double* u, int nr_items, double c, double* level,
                    struct gka_error* err);

struct gka_grouped_result {
  double* z;  // n allocations, owned by the caller
  int k_star;
  double c_star;
};

// Algorithm 1 (Grouped Knapsack Allocation). Groups may be passed in any
// order; they are sorted internally by rho_rep descending. Every item in
// [0, n) must appear in exactly one group. Values never enter beyond the
// representatives, so there is no v argument.
int gka_grouped_allocation(const double* w, const double* u, int n, const struct gka_group* groups,
                           int nr_groups, double budget, struct gka_grouped_result* out,
                           struct gka_error* err);

// Practical grouping construction: sorts items by efficiency ratio v_i/w_i and
// cuts contiguous bins of width 2*delta on that ratio line (the
// metric-grouping tolerance from my_algo.tex, using the ratio itself as the
// 1-D attribute). Each bin's representative is the mean (v, w) of its members.
// Contiguous ratio-sorted bins are automatically order-compatible: every
// earlier group's ratios dominate every later group's.
int gka_group_by_ratio_bins(const double* v, const double* w, int n, double delta,
                            struct gka_groups* out, struct gka_error* err);

// Delta such that binning the middle 90% of the observed ratio v_i/w_i
// distribution (5% trimmed off each tail, to avoid outlier order statistics
// skewing the estimate) into contiguous width-2*delta bins (see
// gka_group_by_ratio_bins) yields roughly nr_groups groups.
int gka_delta_for_group_count(const double* v, const double* w, int n, int nr_groups, double* delta,
                              struct gka_error* err);

// Delta as a fraction (rel_delta, in (0,1)) of the same trimmed ratio
// spread gka_delta_for_group_count uses, rather than a fixed target group
// count. This keeps the grouping tolerance comparable across instances whose
// v, w ranges differ, instead of being an absolute value tied to one scale.
int gka_delta_from_relative_tolerance(const double* v, const double* w, int n, double rel_delta,
                                      double* delta, struct gka_error* err);

#endif  // GKA_SRC_GROUPED_H_
