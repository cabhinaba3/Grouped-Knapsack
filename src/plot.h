#ifndef GKA_SRC_PLOT_H_
#define GKA_SRC_PLOT_H_

#include <stdbool.h>
#include <stddef.h>

#include "error.h"

// Journal-style line figures, rendered by piping a script to gnuplot.

struct gka_series {
  const double* x;  // ascending, positive
  const double* y;
  size_t nr_points;
  const char* title;  // legend entry
  unsigned color;     // 0xRRGGBB
  int point_type;     // gnuplot pointtype: 6 is a circle, 4 a square
};

struct gka_figure {
  const char* x_label;
  const char* y_label;
  bool log_y;  // the x axis is always logarithmic
  const struct gka_series* series;
  size_t nr_series;
};

// Writes the figure to `path` as a vector PDF using gnuplot's pdfcairo
// terminal. Returns only once gnuplot has exited and the file is complete.
int gka_save_figure(const struct gka_figure* figure, const char* path, struct gka_error* err);

#endif  // GKA_SRC_PLOT_H_
