#include "distribution_flags.h"

void gka_add_distribution_flags(struct gka_option_list* list, struct gka_dist_names* names,
                                struct gka_generate_options* opts) {
  gka_add_option(list, "v-dist", GKA_OPTION_STRING, &names->v, "DIST",
                 "Distribution for item values v_i: uniform or normal (default uniform)");
  gka_add_option(list, "v-mean", GKA_OPTION_DOUBLE, &opts->v_spec.mean, "M",
                 "Mean for --v-dist normal (default 50.5)");
  gka_add_option(list, "v-stddev", GKA_OPTION_DOUBLE, &opts->v_spec.stddev, "S",
                 "Stddev for --v-dist normal (default 16.5)");

  gka_add_option(list, "w-dist", GKA_OPTION_STRING, &names->w, "DIST",
                 "Distribution for item costs w_i: uniform or normal (default uniform)");
  gka_add_option(list, "w-mean", GKA_OPTION_DOUBLE, &opts->w_spec.mean, "M",
                 "Mean for --w-dist normal (default 50.5)");
  gka_add_option(list, "w-stddev", GKA_OPTION_DOUBLE, &opts->w_spec.stddev, "S",
                 "Stddev for --w-dist normal (default 16.5)");

  gka_add_option(list, "u-dist", GKA_OPTION_STRING, &names->u, "DIST",
                 "Distribution for capacity limits u_i: uniform or normal (default uniform)");
  gka_add_option(list, "u-mean", GKA_OPTION_DOUBLE, &opts->u_spec.mean, "M",
                 "Mean for --u-dist normal, in [0,1] (default 0.5)");
  gka_add_option(list, "u-stddev", GKA_OPTION_DOUBLE, &opts->u_spec.stddev, "S",
                 "Stddev for --u-dist normal (default 0.1667)");
}

static int resolve_one(const char* flag, const char* name, struct gka_field_spec* spec,
                       struct gka_error* err) {
  if (!gka_parse_distribution(name, &spec->dist))
    return gka_fail(err, "%s: expected 'uniform' or 'normal', got '%s'", flag, name);
  return 0;
}

int gka_resolve_distribution_flags(const struct gka_dist_names* names,
                                   struct gka_generate_options* opts, struct gka_error* err) {
  if (resolve_one("--v-dist", names->v, &opts->v_spec, err) != 0) return -1;
  if (resolve_one("--w-dist", names->w, &opts->w_spec, err) != 0) return -1;
  return resolve_one("--u-dist", names->u, &opts->u_spec, err);
}
