#include <errno.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

#include "cli.h"
#include "data_generate.h"
#include "distribution_flags.h"
#include "error.h"
#include "grouped.h"
#include "harness.h"
#include "parallel.h"
#include "plot.h"

// gka_experiments: runs the three experiments comparing Dantzig's greedy rule
// to the Grouped Knapsack Allocation (runtime and error rate vs n, then error
// rate vs the grouping tolerance delta) and writes their figures to disk.

struct config {
  struct gka_generate_options opts;
  const char* outdir;
  const char* sweep_name;
  long long max_n;
  uint64_t seed_base;
  int nr_seeds;
  int nr_reps;
  int nr_groups;
  // NAN until given, meaning "derive per instance from nr_groups"; otherwise
  // a fraction in (0,1) of the instance's trimmed ratio spread.
  double delta;
  int sens_n;
  int nr_sens_points;
  int nr_sens_seeds;
  int nr_threads;
  struct gka_dist_names dist_names;
};

// Zeroed arrays, or NULL. calloc checks the product for overflow.
static double* alloc_doubles(size_t nr) { return calloc(nr, sizeof(double)); }

static void log_space(double lo, double hi, int nr_points, double* out) {
  const double log_lo = log(lo);
  const double log_hi = log(hi);
  for (int i = 0; i < nr_points; ++i) {
    const double t = nr_points == 1 ? 0.0 : (double)i / (double)(nr_points - 1);
    out[i] = exp(log_lo + t * (log_hi - log_lo));
  }
}

// One instance of n items per seed, from seed_base upwards.
static int generate_seeds(const struct config* cfg, int n, int nr_seeds, double rel_delta,
                          struct gka_instance_batch* batch, struct gka_error* err) {
  struct gka_instance_spec* specs = calloc((size_t)nr_seeds, sizeof *specs);
  if (!specs) return gka_out_of_memory(err);
  for (int s = 0; s < nr_seeds; ++s)
    specs[s] = (struct gka_instance_spec){n, cfg->seed_base + (uint64_t)s};

  const int ret = gka_generate_batch(specs, (size_t)nr_seeds, &cfg->opts, rel_delta, cfg->nr_groups,
                                     batch, err);
  free(specs);
  return ret;
}

struct sweep_series {
  size_t nr_points;
  double* ns;
  double* dantzig_ms;
  double* grouped_ms;
  double* error_pct;
  double* group_counts;
};

static void sweep_series_free(struct sweep_series* series) {
  free(series->ns);
  free(series->dantzig_ms);
  free(series->grouped_ms);
  free(series->error_pct);
  free(series->group_counts);
  *series = (struct sweep_series){0};
}

// Aggregates one item count over its seeds into series entry `idx`.
static int measure_item_count(const struct config* cfg, int n, size_t idx,
                              struct sweep_series* series, struct gka_error* err) {
  struct gka_instance_batch batch;
  if (generate_seeds(cfg, n, cfg->nr_seeds, cfg->delta, &batch, err) != 0) return -1;

  const size_t nr_seeds = (size_t)cfg->nr_seeds;
  const size_t nr_reps = (size_t)cfg->nr_reps;
  double* dantzig_by_seed = alloc_doubles(nr_seeds);
  double* grouped_by_seed = alloc_doubles(nr_seeds);
  double* error_by_seed = alloc_doubles(nr_seeds);
  double* groups_by_seed = alloc_doubles(nr_seeds);
  double* dantzig_reps = alloc_doubles(nr_reps);
  double* grouped_reps = alloc_doubles(nr_reps);
  struct gka_solve_outcome res = {0};
  int ret = 0;
  if (!dantzig_by_seed || !grouped_by_seed || !error_by_seed || !groups_by_seed || !dantzig_reps ||
      !grouped_reps)
    ret = gka_out_of_memory(err);

  for (size_t s = 0; s < nr_seeds && ret == 0; ++s) {
    for (size_t r = 0; r < nr_reps && ret == 0; ++r) {
      struct gka_timings timing;
      ret = gka_time_both(&batch.instances[s], batch.deltas[s], &res, &timing, err);
      if (ret != 0) break;
      dantzig_reps[r] = timing.dantzig_ms;
      grouped_reps[r] = timing.grouped_ms;
    }
    if (ret != 0) break;
    dantzig_by_seed[s] = gka_median(dantzig_reps, nr_reps);
    grouped_by_seed[s] = gka_median(grouped_reps, nr_reps);
    error_by_seed[s] = gka_error_percent(&res);
    groups_by_seed[s] = (double)res.nr_groups;
  }

  if (ret == 0) {
    series->ns[idx] = (double)n;
    series->dantzig_ms[idx] = gka_median(dantzig_by_seed, nr_seeds);
    series->grouped_ms[idx] = gka_median(grouped_by_seed, nr_seeds);
    series->error_pct[idx] = gka_mean(error_by_seed, nr_seeds);
    series->group_counts[idx] = gka_mean(groups_by_seed, nr_seeds);
  }

  gka_solve_outcome_free(&res);
  free(dantzig_by_seed);
  free(grouped_by_seed);
  free(error_by_seed);
  free(groups_by_seed);
  free(dantzig_reps);
  free(grouped_reps);
  gka_instance_batch_free(&batch);
  return ret;
}

static int run_runtime_and_error(const struct config* cfg, const int* counts, size_t nr_counts,
                                 struct sweep_series* series, struct gka_error* err) {
  *series = (struct sweep_series){
      .nr_points = nr_counts,
      .ns = alloc_doubles(nr_counts),
      .dantzig_ms = alloc_doubles(nr_counts),
      .grouped_ms = alloc_doubles(nr_counts),
      .error_pct = alloc_doubles(nr_counts),
      .group_counts = alloc_doubles(nr_counts),
  };
  if (!series->ns || !series->dantzig_ms || !series->grouped_ms || !series->error_pct ||
      !series->group_counts)
    return gka_out_of_memory(err);

  printf("Experiment 1+2: runtime and error rate vs n\n");
  printf("%-8s%-14s%-14s%-10s%-8s", "n", "dantzig_ms", "grouped_ms", "error_%", "avg_m\n");

  for (size_t idx = 0; idx < nr_counts; ++idx) {
    if (measure_item_count(cfg, counts[idx], idx, series, err) != 0) return -1;
    printf("%-8d%-14g%-14g%-10g%-8g\n", counts[idx], series->dantzig_ms[idx],
           series->grouped_ms[idx], series->error_pct[idx], series->group_counts[idx]);
    fflush(stdout);
  }
  return 0;
}

struct sens_series {
  size_t nr_points;
  double* deltas;
  double* error_pct;
  double* group_counts;
};

static void sens_series_free(struct sens_series* series) {
  free(series->deltas);
  free(series->error_pct);
  free(series->group_counts);
  *series = (struct sens_series){0};
}

struct sens_grid {
  const struct gka_instance* instances;
  size_t nr_seeds;
  const double* deltas;
  double* error_grid;  // one row of nr_seeds entries per delta
  double* group_grid;
};

static int solve_cell(size_t task, void* data, struct gka_error* err) {
  const struct sens_grid* grid = data;
  const size_t delta_idx = task / grid->nr_seeds;
  const size_t seed_idx = task % grid->nr_seeds;

  struct gka_solve_outcome res = {0};
  if (gka_solve_both(&grid->instances[seed_idx], grid->deltas[delta_idx], &res, err) != 0)
    return -1;
  grid->error_grid[task] = gka_error_percent(&res);
  grid->group_grid[task] = (double)res.nr_groups;
  gka_solve_outcome_free(&res);
  return 0;
}

static int run_delta_sensitivity(const struct config* cfg, struct sens_series* series,
                                 struct gka_error* err) {
  *series = (struct sens_series){0};
  // The per-instance deltas the batch derives are unused (this function sweeps
  // its own delta values instead), so NAN, "derive from nr_groups", is passed
  // only to get valid instances back.
  struct gka_instance_batch batch;
  if (generate_seeds(cfg, cfg->sens_n, cfg->nr_sens_seeds, NAN, &batch, err) != 0) return -1;

  const size_t nr_points = (size_t)cfg->nr_sens_points;
  const size_t nr_seeds = (size_t)cfg->nr_sens_seeds;
  double* error_grid = NULL;
  double* group_grid = NULL;
  int ret = -1;

  const struct gka_instance* first = &batch.instances[0];
  double delta_max;
  if (gka_delta_for_group_count(first->v, first->w, first->n, 1, &delta_max, err) != 0) goto done;
  const double delta_min = delta_max / 2000.0;

  series->nr_points = nr_points;
  series->deltas = alloc_doubles(nr_points);
  series->error_pct = alloc_doubles(nr_points);
  series->group_counts = alloc_doubles(nr_points);
  error_grid = alloc_doubles(nr_points * nr_seeds);
  group_grid = alloc_doubles(nr_points * nr_seeds);
  if (!series->deltas || !series->error_pct || !series->group_counts || !error_grid ||
      !group_grid) {
    gka_out_of_memory(err);
    goto done;
  }
  log_space(delta_min, delta_max, cfg->nr_sens_points, series->deltas);

  struct sens_grid grid = {batch.instances, nr_seeds, series->deltas, error_grid, group_grid};
  if (gka_parallel_for(nr_points * nr_seeds, solve_cell, &grid, err) != 0) goto done;

  for (size_t d = 0; d < nr_points; ++d) {
    series->error_pct[d] = gka_mean(error_grid + d * nr_seeds, nr_seeds);
    series->group_counts[d] = gka_mean(group_grid + d * nr_seeds, nr_seeds);
  }

  printf("\nExperiment 3: error rate vs delta (n=%d)\n", cfg->sens_n);
  printf("%-14s%-12s%-10s", "delta", "avg_m", "error_%\n");
  for (size_t d = 0; d < nr_points; ++d) {
    printf("%-14g%-12g%-10g\n", series->deltas[d], series->group_counts[d], series->error_pct[d]);
  }
  ret = 0;

done:
  free(error_grid);
  free(group_grid);
  gka_instance_batch_free(&batch);
  return ret;
}

enum { COLOR_RED = 0xC1272C, COLOR_BLUE = 0x1B4F9C, POINT_CIRCLE = 6, POINT_SQUARE = 4 };

// A figure that fails to save is reported, not fatal: the other figures and the
// tables are still worth having.
static void save_figure(const struct gka_figure* figure, const char* outdir, const char* name) {
  const size_t len = strlen(outdir) + strlen(name) + 2;
  char* path = malloc(len);
  if (!path) {
    fprintf(stderr, "Warning: %s was not written correctly (out of memory).\n", name);
    return;
  }
  snprintf(path, len, "%s/%s", outdir, name);

  struct gka_error err;
  struct stat info;
  fflush(stdout);  // keep the tables ahead of this in a combined log
  if (gka_save_figure(figure, path, &err) == 0 && stat(path, &info) == 0 && info.st_size > 1024) {
    fprintf(stderr, "Wrote %s (%lld bytes)\n", path, (long long)info.st_size);
  } else {
    fprintf(stderr, "Warning: %s was not written correctly.\n", path);
  }
  free(path);
}

static void plot_sweep(const struct sweep_series* series, const char* outdir) {
  const struct gka_series runtimes[] = {
      {series->ns, series->dantzig_ms, series->nr_points, "Dantzig", COLOR_BLUE, POINT_CIRCLE},
      {series->ns, series->grouped_ms, series->nr_points, "Grouped", COLOR_RED, POINT_SQUARE},
  };
  const struct gka_figure runtime = {"Number of items n", "Runtime (ms)", true, runtimes, 2};
  save_figure(&runtime, outdir, "runtime_comparison.pdf");

  const struct gka_series errors = {series->ns, series->error_pct, series->nr_points,
                                    "Error",    COLOR_RED,         POINT_CIRCLE};
  const struct gka_figure error = {"Number of items n", "Relative error (%)", false, &errors, 1};
  save_figure(&error, outdir, "error_rate.pdf");
}

static void plot_sensitivity(const struct sens_series* series, int sens_n, const char* outdir) {
  double* floored = alloc_doubles(series->nr_points);
  if (!floored) {
    fprintf(stderr, "Warning: delta_sensitivity.pdf was not written correctly (out of memory).\n");
    return;
  }
  // A log axis cannot show the zero error of a one-item-per-group grouping.
  for (size_t i = 0; i < series->nr_points; ++i)
    floored[i] = series->error_pct[i] < 1e-6 ? 1e-6 : series->error_pct[i];

  char title[32];
  snprintf(title, sizeof title, "n = %d", sens_n);
  const struct gka_series errors = {series->deltas, floored,   series->nr_points,
                                    title,          COLOR_RED, POINT_CIRCLE};
  const struct gka_figure figure = {"Grouping tolerance delta", "Relative error (%)", true, &errors,
                                    1};
  save_figure(&figure, outdir, "delta_sensitivity.pdf");
  free(floored);
}

static const char description[] =
    "  Runs three experiments comparing Dantzig's algorithm "
    "to the Grouped Knapsack Allocation:\n"
    "    1) runtime vs n            -> DIR/runtime_comparison\n"
    "    2) error rate vs n         -> DIR/error_rate\n"
    "    3) error rate vs delta     -> DIR/delta_sensitivity\n";

static const char epilog[] =
    "  Experiments 1-2 sweep n over an increasing sequence.\n"
    "  With --delta unset, each n derives its own delta to target\n"
    "  --num-groups groups, so avg_m stays roughly constant across n.\n"
    "  Pass --delta (a fraction of the ratio spread, in (0,1)) to hold\n"
    "  the relative grouping tolerance fixed instead, so avg_m is free\n"
    "  to grow with n. Being relative keeps it comparable across\n"
    "  instances whose v, w ranges differ.\n"
    "  --v-dist/--w-dist/--u-dist normal rejection-samples outside [lo,hi]\n"
    "  (item values/costs stay positive; capacity limits stay in [0,1]).\n"
    "  Runtime uses median timing over repetitions.\n"
    "  Error rate uses the mean across random instances.\n"
    "  Experiment 3 fixes n and sweeps delta on a log scale.\n"
    "  Timed solves are serial to avoid measuring machine contention.\n"
    "  Figures are written as vector PDF using pdfcairo.\n"
    "  Requires gnuplot >= 5.2.6 with pdfcairo support.\n";

static void build_options(struct config* cfg, struct gka_option_list* list) {
  gka_add_option(list, "help", GKA_OPTION_HELP, NULL, NULL, "Show this message and exit");
  gka_add_option(list, "outdir", GKA_OPTION_STRING, &cfg->outdir, "DIR",
                 "Directory for generated figures (default figures)");
  gka_add_option(list, "seed-base", GKA_OPTION_UINT64, &cfg->seed_base, "N", "First RNG seed");
  gka_add_option(list, "num-seeds", GKA_OPTION_INT, &cfg->nr_seeds, "S",
                 "Instances aggregated per item count (default 10)");
  gka_add_option(list, "reps", GKA_OPTION_INT, &cfg->nr_reps, "R",
                 "Timed repetitions per instance (default 5)");
  gka_add_option(list, "num-groups", GKA_OPTION_INT, &cfg->nr_groups, "M",
                 "Target number of groups for experiments 1-2 when --delta is unset (default 20)");
  gka_add_option(list, "delta", GKA_OPTION_DOUBLE, &cfg->delta, "D",
                 "Grouping tolerance for experiments 1-2 as a fraction of the ratio spread, "
                 "in (0,1); overrides --num-groups (default: derived per n)");
  gka_add_option(list, "budget-ratio", GKA_OPTION_DOUBLE, &cfg->opts.budget_ratio, "B",
                 "C = B * F^w_{[n]}, in (0,1) (default 0.5)");

  gka_add_distribution_flags(list, &cfg->dist_names, &cfg->opts);

  gka_add_option(list, "sweep", GKA_OPTION_STRING, &cfg->sweep_name, "SHAPE",
                 "Item-count sweep: dense or sparse (default dense)");
  gka_add_option(list, "max-n", GKA_OPTION_LLONG, &cfg->max_n, "N",
                 "Largest item count in the sweep (default 100000)");
  gka_add_option(list, "sensitivity-n", GKA_OPTION_INT, &cfg->sens_n, "N",
                 "Fixed item count for experiment 3 (default 5000)");
  gka_add_option(list, "sensitivity-points", GKA_OPTION_INT, &cfg->nr_sens_points, "P",
                 "Delta values swept in experiment 3 (default 25)");
  gka_add_option(list, "sensitivity-seeds", GKA_OPTION_INT, &cfg->nr_sens_seeds, "S",
                 "Instances per delta (default 5)");
  gka_add_option(list, "threads", GKA_OPTION_INT, &cfg->nr_threads, "T",
                 "Worker threads for untimed work (default: all cores)");
}

static int validate(struct config* cfg, enum gka_sweep_shape* sweep, int** counts, int* nr_counts,
                    struct gka_error* err) {
  if (gka_require_positive("--num-seeds", cfg->nr_seeds, err) != 0) return -1;
  if (gka_require_positive("--reps", cfg->nr_reps, err) != 0) return -1;
  if (gka_require_positive("--num-groups", cfg->nr_groups, err) != 0) return -1;
  if (!isnan(cfg->delta) && gka_require_in_open_interval("--delta", cfg->delta, 0.0, 1.0, err) != 0)
    return -1;
  if (gka_resolve_distribution_flags(&cfg->dist_names, &cfg->opts, err) != 0) return -1;
  if (gka_require_positive("--sensitivity-n", cfg->sens_n, err) != 0) return -1;
  if (gka_require_greater_than("--sensitivity-points", cfg->nr_sens_points, 1, err) != 0) return -1;
  if (gka_require_positive("--sensitivity-seeds", cfg->nr_sens_seeds, err) != 0) return -1;
  if (gka_parse_sweep_shape(cfg->sweep_name, sweep, err) != 0) return -1;
  return gka_item_counts(*sweep, cfg->max_n, counts, nr_counts, err);
}

// "mkdir -p": creates path and any missing parents.
static int create_directories(const char* path, struct gka_error* err) {
  char* prefix = strdup(path);
  if (!prefix) return gka_out_of_memory(err);
  for (char* p = prefix; *p != '\0'; ++p) {
    if (p == prefix || *p != '/') continue;
    *p = '\0';
    mkdir(prefix, 0777);  // failures surface in the final mkdir/stat
    *p = '/';
  }
  const int made = mkdir(prefix, 0777);
  const int reason = errno;
  free(prefix);

  struct stat info;
  if (made == 0 || (stat(path, &info) == 0 && S_ISDIR(info.st_mode))) return 0;
  return gka_fail(err, "cannot create directory '%s': %s", path, strerror(reason));
}

static int run(const struct config* cfg, const int* counts, size_t nr_counts,
               struct gka_error* err) {
  struct sweep_series sweep;
  gka_warm_up_cpu();
  int ret = run_runtime_and_error(cfg, counts, nr_counts, &sweep, err);
  if (ret == 0) plot_sweep(&sweep, cfg->outdir);
  sweep_series_free(&sweep);
  if (ret != 0) return ret;

  struct sens_series sens;
  ret = run_delta_sensitivity(cfg, &sens, err);
  if (ret == 0) plot_sensitivity(&sens, cfg->sens_n, cfg->outdir);
  sens_series_free(&sens);
  return ret;
}

int main(int argc, char** argv) {
  struct config cfg = {
      .opts = gka_default_generate_options(),
      .outdir = "figures",
      .sweep_name = "dense",
      .max_n = GKA_DEFAULT_MAX_N,
      .seed_base = 0,
      .nr_seeds = 10,
      .nr_reps = 5,
      .nr_groups = 20,
      .delta = NAN,
      .sens_n = 5000,
      .nr_sens_points = 25,
      .nr_sens_seeds = 5,
      .nr_threads = 0,
      .dist_names = {"uniform", "uniform", "uniform"},
  };
  struct gka_option_list list = {0};
  build_options(&cfg, &list);

  const enum gka_cli_status parsed = gka_cli_parse(argc, argv, description, epilog, &list);
  if (parsed != GKA_CLI_OK) return parsed == GKA_CLI_HELP ? 0 : 1;

  struct gka_error err;
  enum gka_sweep_shape sweep = GKA_SWEEP_DENSE;
  int* counts = NULL;
  int nr_counts = 0;
  if (validate(&cfg, &sweep, &counts, &nr_counts, &err) != 0) {
    fprintf(stderr, "Error: %s\n\n", err.msg);
    gka_cli_print_usage(stderr, argv[0], description, &list, epilog);
    return 1;
  }

  gka_set_thread_limit(cfg.nr_threads);
  if (create_directories(cfg.outdir, &err) != 0) {
    fprintf(stderr, "Error: %s\n", err.msg);
    free(counts);
    return 1;
  }
  fprintf(stderr,
          "Sweep: %s, %d item counts up to %d; untimed work on %d thread(s), timed solves "
          "serial.\n",
          gka_sweep_shape_name(sweep), nr_counts, counts[nr_counts - 1], gka_active_threads());
  if (!isnan(cfg.delta)) {
    fprintf(stderr,
            "Experiments 1-2: relative delta fixed at %g of the ratio spread "
            "(--num-groups ignored).\n",
            cfg.delta);
  } else {
    fprintf(stderr, "Experiments 1-2: delta derived per n to target %d groups.\n", cfg.nr_groups);
  }

  int ret = 0;
  if (run(&cfg, counts, (size_t)nr_counts, &err) != 0) {
    fflush(stdout);
    fprintf(stderr, "Error: %s\n", err.msg);
    ret = 1;
  }
  free(counts);
  return ret;
}
