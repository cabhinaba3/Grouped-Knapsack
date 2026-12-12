#include "dantzig.h"

#include <stdlib.h>

#include "sort.h"

struct efficiency {
  const double* v;
  const double* w;
};

// v[a]/w[a] > v[b]/w[b], written without division since w > 0.
static bool more_efficient(int a, int b, const void* ctx) {
  const struct efficiency* e = ctx;
  return e->v[a] * e->w[b] > e->v[b] * e->w[a];
}

GKA_DEFINE_STABLE_SORT(sort_by_efficiency, more_efficient)

double* gka_dantzig(const double* v, const double* w, const double* u, int n, double budget) {
  const size_t nr = n > 0 ? (size_t)n : 0;
  int* order = malloc((nr ? 2 * nr : 1) * sizeof *order);  // second half: sort scratch
  double* z = calloc(nr ? nr : 1, sizeof *z);
  if (!order || !z) {
    free(order);
    free(z);
    return NULL;
  }

  for (size_t i = 0; i < nr; ++i) order[i] = (int)i;
  const struct efficiency ctx = {v, w};
  sort_by_efficiency(order, order + nr, nr, &ctx);

  double remaining = budget;
  for (size_t i = 0; i < nr; ++i) {
    const int idx = order[i];
    if (remaining <= 0.0) break;
    const double cost = w[idx] * u[idx];
    if (cost <= remaining) {
      z[idx] = u[idx];
      remaining -= cost;
    } else {
      z[idx] = remaining / w[idx];
      break;
    }
  }

  free(order);
  return z;
}

double* gka_dantzig_instance(const struct gka_instance* inst) {
  return gka_dantzig(inst->v, inst->w, inst->u, inst->n, inst->budget);
}

double gka_value(const double* v, const double* z, int n) {
  double total = 0.0;
  for (int i = 0; i < n; ++i) total += v[i] * z[i];
  return total;
}

double gka_average_allocation(const double* z, int n) {
  if (n <= 0) return 0.0;
  double total = 0.0;
  for (int i = 0; i < n; ++i) total += z[i];
  return total / (double)n;
}
