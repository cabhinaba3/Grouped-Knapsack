#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "cli.h"
#include "dantzig.h"
#include "data_generate.h"
#include "distribution_flags.h"
#include "error.h"
#include "harness.h"
#include "parallel.h"

// gka_dantzig: solves one random instance per item count in the sweep with
// both Dantzig's greedy rule and the Grouped Knapsack Allocation, and prints a
// comparison table. Instances are built concurrently, but each solve is timed
// on its own with nothing else running, so the time_ms column stays comparable
// with the curves gka_experiments plots.

struct config {
  struct gka_generate_options opts;
  const char* sweep_name;
  long long max_n;
  int nr_groups;
  double delta;    // NAN until given: derive per instance from nr_groups
  int nr_threads;  // 0 means "every hardware thread"
  struct gka_dist_names dist_names;
};

static const char description[] =
    "  Generates random bounded-fractional-knapsack instances in memory for an\n"
    "  increasing sequence of item counts n and solves each with Dantzig's greedy\n"
    "  algorithm and the Grouped Knapsack Allocation (my_algo.tex). Items are\n"
    "  grouped by binning the efficiency ratio v_i/w_i into contiguous bins of\n"
    "  width 2*delta.\n";

static const char epilog[] =
    "  Solves are timed one at a time regardless of --threads, which only\n"
    "  controls how instances are generated ahead of the timed loop.\n"
    "  --v-dist/--w-dist/--u-dist normal rejection-samples outside [lo,hi]\n"
    "  (item values/costs stay positive; capacity limits stay in [0,1]).\n";

static void build_options(struct config* cfg, struct gka_option_list* list) {
  gka_add_option(list, "help", GKA_OPTION_HELP, NULL, NULL, "Show this message and exit");
  gka_add_option(list, "seed", GKA_OPTION_UINT64, &cfg->opts.seed, "N",
                 "Base RNG seed (default 0)");
  gka_add_option(list, "budget-ratio", GKA_OPTION_DOUBLE, &cfg->opts.budget_ratio, "R",
                 "C = R * F^w_{[n]}, in (0,1) (default 0.5)");
  gka_add_option(list, "sweep", GKA_OPTION_STRING, &cfg->sweep_name, "SHAPE",
                 "Item-count sweep: dense or sparse (default dense)");
  gka_add_option(list, "max-n", GKA_OPTION_LLONG, &cfg->max_n, "N",
                 "Largest item count in the sweep (default 100000)");
  gka_add_option(list, "num-groups", GKA_OPTION_INT, &cfg->nr_groups, "M",
                 "Target number of groups when --delta is unset (default 20)");
  gka_add_option(list, "delta", GKA_OPTION_DOUBLE, &cfg->delta, "D",
                 "Grouping tolerance as a fraction of the ratio spread, in (0,1); "
                 "overrides --num-groups");

  gka_add_distribution_flags(list, &cfg->dist_names, &cfg->opts);

  gka_add_option(list, "threads", GKA_OPTION_INT, &cfg->nr_threads, "T",
                 "Worker threads for instance generation (default: all cores)");
}

static int validate(struct config* cfg, enum gka_sweep_shape* sweep, int** counts, int* nr_counts,
                    struct gka_error* err) {
  if (gka_require_positive("--num-groups", cfg->nr_groups, err) != 0) return -1;
  if (!isnan(cfg->delta) && gka_require_in_open_interval("--delta", cfg->delta, 0.0, 1.0, err) != 0)
    return -1;
  if (gka_resolve_distribution_flags(&cfg->dist_names, &cfg->opts, err) != 0) return -1;
  if (gka_parse_sweep_shape(cfg->sweep_name, sweep, err) != 0) return -1;
  return gka_item_counts(*sweep, cfg->max_n, counts, nr_counts, err);
}

static void print_row(const struct gka_instance* inst, const struct gka_solve_outcome* res,
                      const struct gka_timings* timings) {
  printf("%-8d%-14g%-14g%-16g%-16g%-12g%-6d%-12g%-12g\n", inst->n, inst->budget,
         gka_total_capacity_cost(inst), res->v_star, res->v_grouped, res->v_star - res->v_grouped,
         res->nr_groups, gka_average_allocation(res->z_dantzig, inst->n),
         timings->dantzig_ms + timings->grouped_ms);
}

// Instances are built a chunk at a time rather than all up front: the
// generation of a chunk parallelises cleanly, while peak memory stays bounded
// by one chunk instead of the whole sweep.
static int run_chunk(const struct config* cfg, const int* counts, int nr, struct gka_error* err) {
  struct gka_instance_spec* specs = malloc((size_t)nr * sizeof *specs);
  if (!specs) return gka_out_of_memory(err);
  for (int i = 0; i < nr; ++i) specs[i] = (struct gka_instance_spec){counts[i], cfg->opts.seed};

  struct gka_instance_batch batch;
  int ret =
      gka_generate_batch(specs, (size_t)nr, &cfg->opts, cfg->delta, cfg->nr_groups, &batch, err);
  free(specs);
  if (ret != 0) return ret;

  struct gka_solve_outcome res = {0};
  for (int j = 0; j < nr && ret == 0; ++j) {
    struct gka_timings timings;
    ret = gka_time_both(&batch.instances[j], batch.deltas[j], &res, &timings, err);
    if (ret == 0) print_row(&batch.instances[j], &res, &timings);

    gka_instance_free(&batch.instances[j]);  // release before the next one
  }
  gka_solve_outcome_free(&res);
  gka_instance_batch_free(&batch);
  return ret;
}

int main(int argc, char** argv) {
  struct config cfg = {
      .opts = gka_default_generate_options(),
      .sweep_name = "dense",
      .max_n = GKA_DEFAULT_MAX_N,
      .nr_groups = 20,
      .delta = NAN,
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
  const int chunk = gka_active_threads();

  fprintf(stderr,
          "Sweep: %s, %d item counts up to %d; generating on %d thread(s), timing serially.\n",
          gka_sweep_shape_name(sweep), nr_counts, counts[nr_counts - 1], chunk);

  printf("%-8s%-14s%-14s%-16s%-16s%-12s%-6s%-12s%-12s\n", "n", "C", "F_total", "V*(dantzig)",
         "V^gp(grouped)", "E=V*-V^gp", "m", "avg_z", "time_ms");

  gka_warm_up_cpu();
  int ret = 0;
  for (int start = 0; start < nr_counts;) {
    const int nr = nr_counts - start < chunk ? nr_counts - start : chunk;
    if (run_chunk(&cfg, counts + start, nr, &err) != 0) {
      fflush(stdout);
      fprintf(stderr, "Error: %s\n", err.msg);
      ret = 1;
      break;
    }
    start += nr;
  }

  free(counts);
  return ret;
}
