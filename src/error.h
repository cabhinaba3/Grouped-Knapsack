#ifndef GKA_SRC_ERROR_H_
#define GKA_SRC_ERROR_H_

#include <stdarg.h>
#include <stdio.h>

// Failure reporting. A function that can fail returns 0 on success, or -1
// after writing the reason into the gka_error its caller passed in.
struct gka_error {
  char msg[256];
};

#if defined(__GNUC__)
__attribute__((format(printf, 2, 3)))
#endif
static inline int gka_fail(struct gka_error* err, const char* fmt, ...) {
  va_list args;
  va_start(args, fmt);
  vsnprintf(err->msg, sizeof err->msg, fmt, args);
  va_end(args);
  return -1;
}

static inline int gka_out_of_memory(struct gka_error* err) {
  return gka_fail(err, "out of memory");
}

#endif  // GKA_SRC_ERROR_H_
