#include "grouped.h"

#include <stdlib.h>

#include "sort.h"

void gka_groups_free(struct gka_groups* groups) {
  free(groups->groups);
  free(groups->item_buf);
  *groups = (struct gka_groups){0};
}

static bool smaller_key(int a, int b, const void* ctx) {
  const double* key = ctx;
  return key[a] < key[b];
}

// rho_rep(a) > rho_rep(b), i.e. v_rep_a/w_rep_a > v_rep_b/w_rep_b.
static bool higher_representative_ratio(int a, int b, const void* ctx) {
  const struct gka_group* groups = ctx;
  return groups[a].v_rep / groups[a].w_rep > groups[b].v_rep / groups[b].w_rep;
}

GKA_DEFINE_STABLE_SORT(sort_ascending, smaller_key)
GKA_DEFINE_STABLE_SORT(sort_by_representative, higher_representative_ratio)

int gka_water_level(const double* w, const double* u, int nr_items, double c, double* level,
                    struct gka_error* err) {
  if (nr_items <= 0) {
    if (c <= 0.0) {
      *level = 0.0;
      return 0;
    }
    return gka_fail(err, "gka_water_level: c must be 0 for an empty group");
  }

  if (c <= 0.0) {
    *level = 0.0;
    return 0;
  }

  double total_cost = 0.0;
  double max_limit = u[0];
  for (int i = 0; i < nr_items; ++i) {
    total_cost += w[i] * u[i];
    if (u[i] > max_limit) max_limit = u[i];
  }
  if (c >= total_cost) {
    *level = max_limit;
    return 0;
  }

  int* order = malloc(2 * (size_t)nr_items * sizeof *order);  // second half: sort scratch
  if (!order) return gka_out_of_memory(err);
  for (int i = 0; i < nr_items; ++i) order[i] = i;
  sort_ascending(order, order + nr_items, (size_t)nr_items, u);

  double prev_limit = 0.0;
  double cost_below = 0.0;
  double weight_sum = 0.0;
  for (int i = 0; i < nr_items; ++i) weight_sum += w[i];

  for (int i = 0; i < nr_items; ++i) {
    const int idx = order[i];
    const double step = u[idx] - prev_limit;
    if (cost_below + weight_sum * step >= c) {
      *level = prev_limit + (c - cost_below) / weight_sum;
      free(order);
      return 0;
    }
    cost_below += weight_sum * step;
    weight_sum -= w[idx];
    prev_limit = u[idx];
  }

  // Unreachable when c < total_cost and every w_i > 0: the loop above
  // accumulates exactly total_cost by its last iteration, so the
  // return inside the loop always fires first.
  free(order);
  return gka_fail(err, "gka_water_level: failed to converge");
}

int gka_grouped_allocation(const double* w, const double* u, int n, const struct gka_group* groups,
                           int nr_groups, double budget, struct gka_grouped_result* out,
                           struct gka_error* err) {
  *out = (struct gka_grouped_result){.z = NULL, .k_star = -1, .c_star = 0.0};
  if (nr_groups <= 0) return gka_fail(err, "gka_grouped_allocation: need at least one group");

  int ret = -1;
  const size_t nr = n > 0 ? (size_t)n : 0;
  const size_t m = (size_t)nr_groups;
  char* covered = calloc(nr ? nr : 1, 1);
  int* order = NULL;
  double* prefix_cost = NULL;
  double* z = NULL;
  double* sub = NULL;
  if (!covered) goto err_nomem;

  for (size_t k = 0; k < m; ++k) {
    if (groups[k].w_rep <= 0.0) {
      gka_fail(err, "gka_grouped_allocation: representative w_rep must be positive");
      goto out_free;
    }
    for (int j = 0; j < groups[k].nr_items; ++j) {
      const int item = groups[k].items[j];
      if (item < 0 || item >= n) {
        gka_fail(err, "gka_grouped_allocation: item index out of range");
        goto out_free;
      }
      if (covered[item]) {
        gka_fail(err, "gka_grouped_allocation: groups must not overlap");
        goto out_free;
      }
      covered[item] = 1;
    }
  }
  for (size_t i = 0; i < nr; ++i) {
    if (!covered[i]) {
      gka_fail(err, "gka_grouped_allocation: groups must cover every item exactly once");
      goto out_free;
    }
  }

  order = malloc(2 * m * sizeof *order);  // second half: sort scratch
  prefix_cost = malloc(m * sizeof *prefix_cost);
  if (!order || !prefix_cost) goto err_nomem;
  for (size_t k = 0; k < m; ++k) order[k] = (int)k;
  sort_by_representative(order, order + m, m, groups);

  double sum = 0.0;
  for (size_t k = 0; k < m; ++k) {
    const struct gka_group* group = &groups[order[k]];
    double cost = 0.0;
    for (int j = 0; j < group->nr_items; ++j) {
      const int idx = group->items[j];
      cost += w[idx] * u[idx];
    }
    sum += cost;
    prefix_cost[k] = sum;
  }

  int k_star = -1;
  for (size_t k = 0; k < m; ++k) {
    if (prefix_cost[k] > budget) {
      k_star = (int)k;
      break;
    }
  }
  if (k_star == -1) {
    gka_fail(err, "gka_grouped_allocation: C >= F^w_{[n]}, violates C < F^w_{[n]}");
    goto out_free;
  }

  const double cost_before = k_star == 0 ? 0.0 : prefix_cost[k_star - 1];
  const double c_star = budget - cost_before;

  z = calloc(nr ? nr : 1, sizeof *z);
  if (!z) goto err_nomem;
  for (int k = 0; k < k_star; ++k) {
    const struct gka_group* group = &groups[order[k]];
    for (int j = 0; j < group->nr_items; ++j) {
      const int idx = group->items[j];
      z[idx] = u[idx];
    }
  }
  // Groups after k_star stay at 0, already the default.

  const struct gka_group* boundary = &groups[order[k_star]];
  const size_t nr_items = boundary->nr_items > 0 ? (size_t)boundary->nr_items : 0;
  sub = malloc((nr_items ? 2 * nr_items : 1) * sizeof *sub);  // w then u of the members
  if (!sub) goto err_nomem;
  double* w_sub = sub;
  double* u_sub = sub + nr_items;
  for (size_t j = 0; j < nr_items; ++j) {
    const int idx = boundary->items[j];
    w_sub[j] = w[idx];
    u_sub[j] = u[idx];
  }
  double zeta;
  if (gka_water_level(w_sub, u_sub, boundary->nr_items, c_star, &zeta, err) != 0) goto out_free;
  for (size_t j = 0; j < nr_items; ++j) {
    const int idx = boundary->items[j];
    z[idx] = zeta < u[idx] ? zeta : u[idx];
  }

  *out = (struct gka_grouped_result){.z = z, .k_star = k_star, .c_star = c_star};
  z = NULL;
  ret = 0;
  goto out_free;

err_nomem:
  gka_out_of_memory(err);
out_free:
  free(covered);
  free(order);
  free(prefix_cost);
  free(z);
  free(sub);
  return ret;
}

// Appends the group holding order[start..end), represented by its mean (v, w).
static void add_group(struct gka_groups* out, const double* v, const double* w, const int* order,
                      int start, int end) {
  double v_sum = 0.0, w_sum = 0.0;
  for (int i = start; i < end; ++i) {
    v_sum += v[order[i]];
    w_sum += w[order[i]];
  }
  const int nr_items = end - start;
  out->groups[out->nr_groups++] = (struct gka_group){.items = order + start,
                                                     .nr_items = nr_items,
                                                     .v_rep = v_sum / nr_items,
                                                     .w_rep = w_sum / nr_items};
}

int gka_group_by_ratio_bins(const double* v, const double* w, int n, double delta,
                            struct gka_groups* out, struct gka_error* err) {
  *out = (struct gka_groups){0};
  if (delta <= 0.0) return gka_fail(err, "gka_group_by_ratio_bins: delta must be positive");
  if (n <= 0) return 0;

  double* ratio = malloc((size_t)n * sizeof *ratio);
  int* order = malloc((size_t)n * sizeof *order);
  int* tmp = malloc((size_t)n * sizeof *tmp);
  // At most one group per item; only the entries in use are ever touched.
  struct gka_group* groups = malloc((size_t)n * sizeof *groups);
  if (!ratio || !order || !tmp || !groups) {
    free(ratio);
    free(order);
    free(tmp);
    free(groups);
    return gka_out_of_memory(err);
  }

  for (int i = 0; i < n; ++i) ratio[i] = v[i] / w[i];
  for (int i = 0; i < n; ++i) order[i] = i;
  sort_ascending(order, tmp, (size_t)n, ratio);

  // The sorted order doubles as the item storage: every bin is a slice of it.
  out->groups = groups;
  out->item_buf = order;

  int start = 0;
  double bin_start = ratio[order[0]];
  for (int i = 0; i < n; ++i) {
    if (i > start && ratio[order[i]] > bin_start + 2.0 * delta) {
      add_group(out, v, w, order, start, i);
      start = i;
      bin_start = ratio[order[i]];
    }
  }
  add_group(out, v, w, order, start, n);

  free(ratio);
  free(tmp);
  return 0;
}

static int cmp_double(const void* a, const void* b) {
  const double x = *(const double*)a;
  const double y = *(const double*)b;
  return (x > y) - (x < y);
}

// The trimmed (5%-95%) spread of the ratio v_i/w_i distribution.
//
// The raw min/max ratio is an outlier-sensitive statistic that widens as n
// grows (more extreme order statistics get sampled), which would otherwise
// make a delta derived from it drift with n even though the bulk of the ratio
// distribution hasn't changed. Trimming the extreme tails ties delta to that
// bulk instead.
static int trimmed_ratio_spread(const double* v, const double* w, int n, const char* caller,
                                double* spread, struct gka_error* err) {
  if (n <= 0) return gka_fail(err, "%s: need at least one item", caller);

  double* ratio = malloc((size_t)n * sizeof *ratio);
  if (!ratio) return gka_out_of_memory(err);
  for (int i = 0; i < n; ++i) ratio[i] = v[i] / w[i];
  qsort(ratio, (size_t)n, sizeof *ratio, cmp_double);

  const double trim_fraction = 0.05;
  const int trim = (int)(trim_fraction * (double)n);
  int lo = trim;
  int hi = n - 1 - trim;
  if (lo >= hi) {  // too few items to trim meaningfully
    lo = 0;
    hi = n - 1;
  }

  *spread = ratio[hi] - ratio[lo];
  free(ratio);
  return 0;
}

int gka_delta_for_group_count(const double* v, const double* w, int n, int nr_groups, double* delta,
                              struct gka_error* err) {
  if (nr_groups <= 0) return gka_fail(err, "gka_delta_for_group_count: nr_groups must be positive");
  double range;
  if (trimmed_ratio_spread(v, w, n, "gka_delta_for_group_count", &range, err) != 0) return -1;
  // A degenerate range means the (trimmed) ratios are identical: one group.
  *delta = range <= 0.0 ? 1.0 : range / (2.0 * nr_groups);
  return 0;
}

int gka_delta_from_relative_tolerance(const double* v, const double* w, int n, double rel_delta,
                                      double* delta, struct gka_error* err) {
  if (rel_delta <= 0.0 || rel_delta >= 1.0)
    return gka_fail(err, "gka_delta_from_relative_tolerance: rel_delta must be in (0,1)");
  double range;
  if (trimmed_ratio_spread(v, w, n, "gka_delta_from_relative_tolerance", &range, err) != 0)
    return -1;
  // A degenerate range means the (trimmed) ratios are identical: one group.
  *delta = range <= 0.0 ? 1.0 : rel_delta * range;
  return 0;
}
