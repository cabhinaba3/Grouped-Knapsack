#ifndef GKA_SRC_PARALLEL_H_
#define GKA_SRC_PARALLEL_H_

#include <stddef.h>

#include "error.h"

// A parallel-for over POSIX threads. Workers are created for one call and
// joined before it returns, so nothing of ours is still running (or spinning)
// while a solve is being timed.

// Number of hardware threads, or 1 when the platform will not say.
int gka_hardware_threads(void);

// Caps how many threads gka_parallel_for may use. max_threads <= 0 means
// "leave the default alone", i.e. use every core. Set it in main() before any
// gka_parallel_for.
void gka_set_thread_limit(int max_threads);

// Threads available after the cap.
int gka_active_threads(void);

// One task. Runs concurrently with other indices; on failure it writes the
// reason into err and returns -1.
typedef int (*gka_task_fn_t)(size_t idx, void* data, struct gka_error* err);

// Runs fn(i, data, ...) for every i in [0, nr_tasks), in parallel and in no
// particular order. If any call fails, the remaining ones still run, and this
// returns -1 with the lowest-index failure in err, so the report does not
// depend on scheduling.
int gka_parallel_for(size_t nr_tasks, gka_task_fn_t fn, void* data, struct gka_error* err);

#endif  // GKA_SRC_PARALLEL_H_
