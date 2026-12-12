#ifndef GKA_SRC_DISTRIBUTION_FLAGS_H_
#define GKA_SRC_DISTRIBUTION_FLAGS_H_

#include "cli.h"
#include "data_generate.h"
#include "error.h"

// Shared "--{v,w,u}-dist/-mean/-stddev" flag wiring for the three randomly
// drawn instance fields, used by both gka_dantzig and gka_experiments so the
// flag registration, help text and error-prefixing are written once instead of
// once per binary.

// The --{v,w,u}-dist values as typed.
struct gka_dist_names {
  const char* v;
  const char* w;
  const char* u;
};

// Registers all nine flags (three each for v, w, u) against the name strings
// and the specs in opts.
void gka_add_distribution_flags(struct gka_option_list* list, struct gka_dist_names* names,
                                struct gka_generate_options* opts);

// Parses the three names into their gka_field_spec.dist once gka_cli_parse has
// succeeded, prefixing the owning flag on failure.
int gka_resolve_distribution_flags(const struct gka_dist_names* names,
                                   struct gka_generate_options* opts, struct gka_error* err);

#endif  // GKA_SRC_DISTRIBUTION_FLAGS_H_
