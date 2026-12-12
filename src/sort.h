#ifndef GKA_SRC_SORT_H_
#define GKA_SRC_SORT_H_

#include <stdbool.h>
#include <stddef.h>
#include <string.h>

// Stable sort of an array of item indices. Ties have to keep their original
// order, or allocations change, and qsort does not promise that.
//
// GKA_DEFINE_STABLE_SORT(name, less) defines
//
//   static void name(int* items, int* tmp, size_t nr, const void* ctx);
//
// sorting items[0..nr) by less(a, b, ctx), "a must come before b". tmp
// must have room for nr ints. It is a macro so that each comparison is
// inlined: the sorts dominate the runtimes the experiments measure.
//
// The shape is that of libc++'s std::stable_sort (top-down merge sort that
// alternates between items and tmp, insertion sort below a cut-off), so
// runtimes stay comparable with the earlier C++ implementation.

#define GKA_INSERTION_SORT_MAX 128  // sorted in place by insertion
#define GKA_INSERTION_COPY_MAX 8    // the same, when the result goes to tmp

#define GKA_DEFINE_STABLE_SORT(name, less)                                                         \
  static inline void name##_insertion(int* items, size_t nr, const void* ctx) {                    \
    for (size_t i = 1; i < nr; ++i) {                                                              \
      const int item = items[i];                                                                   \
      size_t j = i;                                                                                \
      for (; j > 0 && less(item, items[j - 1], ctx); --j) items[j] = items[j - 1];                 \
      items[j] = item;                                                                             \
    }                                                                                              \
  }                                                                                                \
                                                                                                   \
  /* Merges items[0..half) and items[half..nr) into out. Takes from the right    */                \
  /* run only when strictly smaller: that is stability.                          */                \
  static inline void name##_merge(const int* items, size_t half, size_t nr, int* out,              \
                                  const void* ctx) {                                               \
    size_t i = 0, j = half, k = 0;                                                                 \
    while (i < half && j < nr) out[k++] = less(items[j], items[i], ctx) ? items[j++] : items[i++]; \
    while (i < half) out[k++] = items[i++];                                                        \
    while (j < nr) out[k++] = items[j++];                                                          \
  }                                                                                                \
                                                                                                   \
  static void name##_into(int* items, int* out, size_t nr, const void* ctx);                       \
                                                                                                   \
  /* Sorts items in place. */                                                                      \
  static void name(int* items, int* tmp, size_t nr, const void* ctx) {                             \
    if (nr <= GKA_INSERTION_SORT_MAX) {                                                            \
      name##_insertion(items, nr, ctx);                                                            \
      return;                                                                                      \
    }                                                                                              \
    const size_t half = nr / 2;                                                                    \
    name##_into(items, tmp, half, ctx);                                                            \
    name##_into(items + half, tmp + half, nr - half, ctx);                                         \
    name##_merge(tmp, half, nr, items, ctx);                                                       \
  }                                                                                                \
                                                                                                   \
  /* Sorts items into out, using both as working space. */                                         \
  static void name##_into(int* items, int* out, size_t nr, const void* ctx) {                      \
    if (nr <= GKA_INSERTION_COPY_MAX) {                                                            \
      memcpy(out, items, nr * sizeof *out);                                                        \
      name##_insertion(out, nr, ctx);                                                              \
      return;                                                                                      \
    }                                                                                              \
    const size_t half = nr / 2;                                                                    \
    name(items, out, half, ctx);                                                                   \
    name(items + half, out + half, nr - half, ctx);                                                \
    name##_merge(items, half, nr, out, ctx);                                                       \
  }

#endif  // GKA_SRC_SORT_H_
