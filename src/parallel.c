#include "parallel.h"

#include <pthread.h>
#include <stdatomic.h>
#include <unistd.h>

enum { MAX_WORKERS = 256 };

static int gka_thread_limit = 0;  // <= 0: every hardware thread

int gka_hardware_threads(void) {
  const long nr_cpus = sysconf(_SC_NPROCESSORS_ONLN);
  return nr_cpus > 0 ? (int)nr_cpus : 1;
}

void gka_set_thread_limit(int max_threads) { gka_thread_limit = max_threads; }

int gka_active_threads(void) {
  return gka_thread_limit > 0 ? gka_thread_limit : gka_hardware_threads();
}

struct pfor_job {
  gka_task_fn_t fn;
  void* data;
  size_t nr_tasks;
  atomic_size_t next_task;
  pthread_mutex_t lock;
  size_t err_idx;  // == nr_tasks while nothing has failed
  struct gka_error err;
};

static void* run_tasks(void* arg) {
  struct pfor_job* job = arg;
  for (;;) {
    const size_t i = atomic_fetch_add(&job->next_task, 1);
    if (i >= job->nr_tasks) return NULL;

    struct gka_error err;
    if (job->fn(i, job->data, &err) != 0) {
      pthread_mutex_lock(&job->lock);
      if (i < job->err_idx) {
        job->err_idx = i;
        job->err = err;
      }
      pthread_mutex_unlock(&job->lock);
    }
  }
}

int gka_parallel_for(size_t nr_tasks, gka_task_fn_t fn, void* data, struct gka_error* err) {
  if (nr_tasks == 0) return 0;

  struct pfor_job job = {.fn = fn, .data = data, .nr_tasks = nr_tasks, .err_idx = nr_tasks};
  atomic_init(&job.next_task, 0);
  if (pthread_mutex_init(&job.lock, NULL) != 0) return gka_fail(err, "could not create a mutex");

  size_t nr_threads = (size_t)gka_active_threads();
  if (nr_threads > nr_tasks) nr_threads = nr_tasks;
  if (nr_threads > MAX_WORKERS) nr_threads = MAX_WORKERS;

  // The calling thread is one of the workers. A thread that fails to start is
  // not an error: the others, including this one, pick up its share.
  pthread_t workers[MAX_WORKERS];
  size_t nr_started = 0;
  while (nr_started + 1 < nr_threads &&
         pthread_create(&workers[nr_started], NULL, run_tasks, &job) == 0)
    ++nr_started;
  run_tasks(&job);
  for (size_t i = 0; i < nr_started; ++i) pthread_join(workers[i], NULL);
  pthread_mutex_destroy(&job.lock);

  if (job.err_idx == nr_tasks) return 0;
  *err = job.err;
  return -1;
}
