#ifndef GKA_SRC_DANTZIG_H_
#define GKA_SRC_DANTZIG_H_

#include "data_generate.h"

// A1: Dantzig's greedy algorithm for the bounded fractional knapsack.
//
// Sorting items by efficiency v_i/w_i descending and greedily filling each to
// its capacity limit u_i is optimal for the LP relaxation (eq:P in the paper),
// since the problem decomposes into a chain of single-item trade-offs ordered
// by marginal value per unit cost.

// Sorts items by v_i/w_i descending (stable), fills z_i = u_i while the item's
// cost w_i*u_i still fits the remaining budget, gives the first item that
// doesn't fit whatever fraction the remaining budget allows, and leaves the
// rest at 0. v, w, u have n entries. Returns the n allocations, which the
// caller frees, or NULL when out of memory.
double* gka_dantzig(const double* v, const double* w, const double* u, int n, double budget);

// Convenience form operating directly on a generated instance.
double* gka_dantzig_instance(const struct gka_instance* inst);

// A5: total value sum_i v_i * z_i.
double gka_value(const double* v, const double* z, int n);

// Mean allocation (1/n) * sum_i z_i, i.e. the average fraction of an item's
// capacity limit taken up across all items (z_i in [0, u_i] subset [0,1]).
double gka_average_allocation(const double* z, int n);

#endif  // GKA_SRC_DANTZIG_H_
