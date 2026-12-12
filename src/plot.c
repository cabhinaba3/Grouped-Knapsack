#include "plot.h"

#include <signal.h>
#include <stdio.h>
#include <sys/wait.h>

// Single-quoted gnuplot strings take no escapes or `command` substitution; the
// only special character is the quote itself, which is doubled.
static void write_quoted(FILE* gp, const char* str) {
  fputc('\'', gp);
  for (const char* p = str; *p != '\0'; ++p) {
    if (*p == '\'') fputc('\'', gp);
    fputc(*p, gp);
  }
  fputc('\'', gp);
}

static void write_style(FILE* gp, const struct gka_series* series) {
  fprintf(gp,
          "with linespoints linecolor rgb '#%06X' dashtype 1 linewidth 1.2 "
          "pointsize 0.6666666667 pointtype %d",
          series->color, series->point_type);
}

static void write_script(FILE* gp, const struct gka_figure* figure, const char* path) {
  fputs("set terminal pdfcairo enhanced color\nset output ", gp);
  write_quoted(gp, path);
  fputs(
      "\n"
      "set lmargin at screen 0.16\n"
      "set rmargin at screen 0.95\n"
      "set bmargin at screen 0.17\n"
      "set tmargin at screen 0.93\n"
      "set border 15 linecolor 'black' linewidth 1\n"
      "set grid xtics ytics linecolor rgb '0xD8262626' dashtype 1 linewidth 0.5 linetype -1\n"
      "set format x '%g'\n"
      "set format y '%g'\n"
      "set xtics textcolor rgb '#262626'\n"
      "set ytics textcolor rgb '#262626'\n"
      "set key on inside right top vertical Left opaque reverse noinvert width 1 "
      "noautotitle box linecolor rgb 'black' dashtype 1 linewidth 0.5 linetype -1\n",
      gp);
  fprintf(gp, "set logscale %s\n", figure->log_y ? "xy" : "x");
  fputs("set xlabel ", gp);
  write_quoted(gp, figure->x_label);
  fputs("\nset ylabel ", gp);
  write_quoted(gp, figure->y_label);
  fputc('\n', gp);

  // A little padding at both ends of the logarithmic x axis.
  const double pad = 1.12;
  const struct gka_series* first = &figure->series[0];
  fprintf(gp, "set xrange [%.17g:%.17g]\n", first->x[0] / pad,
          first->x[first->nr_points - 1] * pad);

  for (size_t s = 0; s < figure->nr_series; ++s) {
    const struct gka_series* series = &figure->series[s];
    fprintf(gp, "$series%zu << EOD\n", s);
    for (size_t i = 0; i < series->nr_points; ++i)
      fprintf(gp, "%.17g %.17g\n", series->x[i], series->y[i]);
    fputs("EOD\n", gp);
  }

  fputs("plot ", gp);
  for (size_t s = 0; s < figure->nr_series; ++s) {
    fprintf(gp, "%s$series%zu ", s == 0 ? "" : ", ", s);
    write_style(gp, &figure->series[s]);
    fputs(" title ", gp);
    write_quoted(gp, figure->series[s].title);
  }
  fputc('\n', gp);
}

int gka_save_figure(const struct gka_figure* figure, const char* path, struct gka_error* err) {
  // gnuplot reads the script line by line, so a newline cannot be quoted.
  for (const char* p = path; *p != '\0'; ++p) {
    if (*p == '\n') return gka_fail(err, "figure path must not contain a newline");
  }

  // If gnuplot is missing or quits early, writing to the pipe must fail with an
  // error here rather than kill the process with SIGPIPE.
  struct sigaction sa = {0};
  struct sigaction old_sa;
  sa.sa_handler = SIG_IGN;
  sigemptyset(&sa.sa_mask);
  sigaction(SIGPIPE, &sa, &old_sa);

  int ret = 0;
  FILE* gp = popen("gnuplot", "w");
  if (!gp) {
    ret = gka_fail(err, "could not start gnuplot");
  } else {
    write_script(gp, figure, path);
    const bool write_failed = ferror(gp) != 0;
    const int wstatus = pclose(gp);
    if (write_failed || wstatus == -1 || !WIFEXITED(wstatus) || WEXITSTATUS(wstatus) != 0)
      ret = gka_fail(err, "gnuplot failed");
  }

  sigaction(SIGPIPE, &old_sa, NULL);
  return ret;
}
