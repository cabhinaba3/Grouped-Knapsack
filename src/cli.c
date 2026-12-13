#include "cli.h"

#include <assert.h>
#include <ctype.h>
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

enum { LINE_WIDTH = 80, MIN_COLUMN = 23, MIN_DESC_WIDTH = 40 };

void gka_add_option(struct gka_option_list* list, const char* name, enum gka_option_type type,
                    void* dest, const char* arg_name, const char* help) {
  assert(list->nr_opts < GKA_MAX_OPTIONS);
  list->opts[list->nr_opts++] = (struct gka_option){name, type, dest, arg_name, help};
}

// The left-hand column for one option; returns its length.
static size_t format_label(const struct gka_option* opt, char* label, size_t size) {
  const int len = opt->type == GKA_OPTION_HELP
                      ? snprintf(label, size, "  -h [ --%s ]", opt->name)
                      : snprintf(label, size, "  --%s %s", opt->name, opt->arg_name);
  return (size_t)len;
}

// Prints text starting at column `indent`, wrapping at word boundaries.
static void print_wrapped(FILE* fp, const char* str, size_t indent) {
  const size_t width = LINE_WIDTH - 1 - indent;
  const size_t len = strlen(str);
  size_t begin = 0;
  while (begin < len) {
    if (begin > 0 && str[begin] == ' ' && begin + 1 < len && str[begin + 1] != ' ') ++begin;
    size_t end = len - begin < width ? len : begin + width;
    if (end < len && str[end - 1] != ' ' && str[end] != ' ') {
      size_t word = end;
      while (word > begin && str[word - 1] != ' ') --word;
      if (word != begin && end - word < width / 2) end = word;
    }
    fwrite(str + begin, 1, end - begin, fp);
    if (end < len) fprintf(fp, "\n%*s", (int)indent, "");
    begin = end;
  }
  fputc('\n', fp);
}

void gka_cli_print_usage(FILE* fp, const char* prog, const char* desc,
                         const struct gka_option_list* list, const char* epilog) {
  fprintf(fp, "Usage: %s [OPTIONS]\n\n%s\nOptions:\n", prog, desc);

  char label[64];
  size_t col = MIN_COLUMN;
  for (size_t i = 0; i < list->nr_opts; ++i) {
    const size_t len = format_label(&list->opts[i], label, sizeof label);
    if (len > col) col = len;
  }
  if (col > LINE_WIDTH - MIN_DESC_WIDTH - 1) col = LINE_WIDTH - MIN_DESC_WIDTH - 1;
  ++col;

  for (size_t i = 0; i < list->nr_opts; ++i) {
    format_label(&list->opts[i], label, sizeof label);
    fprintf(fp, "%-*s", (int)col, label);
    print_wrapped(fp, list->opts[i].help, col);
  }

  if (epilog[0] != '\0') fprintf(fp, "\n%s", epilog);
}

// Integers and reals must use the whole string, with no surrounding spaces.
static bool starts_cleanly(const char* str) {
  return str[0] != '\0' && !isspace((unsigned char)str[0]);
}

static bool convert_value(const struct gka_option* opt, const char* str) {
  if (opt->type == GKA_OPTION_STRING) {
    *(const char**)opt->dest = str;
    return true;
  }
  if (!starts_cleanly(str)) return false;

  char* end = NULL;
  errno = 0;
  switch (opt->type) {
    case GKA_OPTION_INT: {
      const long long val = strtoll(str, &end, 10);
      if (errno != 0 || *end != '\0' || val < INT_MIN || val > INT_MAX) return false;
      *(int*)opt->dest = (int)val;
      return true;
    }
    case GKA_OPTION_LLONG: {
      const long long val = strtoll(str, &end, 10);
      if (errno != 0 || *end != '\0') return false;
      *(long long*)opt->dest = val;
      return true;
    }
    case GKA_OPTION_UINT64: {
      // As strtoull defines it, "-1" wraps to the largest value.
      const unsigned long long val = strtoull(str, &end, 10);
      if (errno != 0 || *end != '\0') return false;
      *(uint64_t*)opt->dest = (uint64_t)val;
      return true;
    }
    case GKA_OPTION_DOUBLE: {
      const double val = strtod(str, &end);
      if (errno != 0 || *end != '\0' || !isfinite(val)) return false;
      *(double*)opt->dest = val;
      return true;
    }
    default:
      return false;
  }
}

static int cmp_opt_name(const void* a, const void* b) {
  const struct gka_option* const* x = a;
  const struct gka_option* const* y = b;
  return strcmp((*x)->name, (*y)->name);
}

// The option named name[0..len): an exact match, else the only option the
// name is a prefix of. NULL, with err filled in, when there is no such option.
static const struct gka_option* find_option(const struct gka_option_list* list, const char* name,
                                            size_t len, const char* arg, struct gka_error* err) {
  const struct gka_option* matches[GKA_MAX_OPTIONS];
  size_t nr_matches = 0;
  for (size_t i = 0; i < list->nr_opts; ++i) {
    const struct gka_option* opt = &list->opts[i];
    if (strncmp(opt->name, name, len) != 0) continue;
    if (opt->name[len] == '\0') return opt;
    matches[nr_matches++] = opt;
  }
  if (nr_matches == 1) return matches[0];
  if (nr_matches == 0) {
    gka_fail(err, "unrecognised option '%s'", arg);
    return NULL;
  }

  qsort(matches, nr_matches, sizeof *matches, cmp_opt_name);
  char names[200] = "";
  size_t pos = 0;
  for (size_t i = 0; i < nr_matches && pos < sizeof names; ++i) {
    const char* sep = i == 0 ? "" : i + 1 < nr_matches ? ", " : ", and ";
    pos += (size_t)snprintf(names + pos, sizeof names - pos, "%s'--%s'", sep, matches[i]->name);
  }
  gka_fail(err, "option '--%.*s' is ambiguous and matches %s", (int)len, name, names);
  return NULL;
}

struct parsed_arg {
  const struct gka_option* opt;
  const char* val;  // NULL for --help
};

// First pass: identify every option and its value, without converting. Returns
// the number of occurrences, or -1.
static int tokenize(int argc, char** argv, const struct gka_option_list* list,
                    struct parsed_arg* args, struct gka_error* err) {
  int nr_args = 0;
  for (int i = 1; i < argc; ++i) {
    const char* arg = argv[i];
    if (arg[0] != '-' || arg[1] == '\0') continue;  // positional
    if (strcmp(arg, "--") == 0) break;

    if (arg[1] != '-') {
      const struct gka_option* help_opt = NULL;
      if (strcmp(arg, "-h") == 0) {
        for (size_t k = 0; k < list->nr_opts && !help_opt; ++k) {
          if (list->opts[k].type == GKA_OPTION_HELP) help_opt = &list->opts[k];
        }
      }
      if (!help_opt) return gka_fail(err, "unrecognised option '%s'", arg);
      args[nr_args++] = (struct parsed_arg){help_opt, NULL};
      continue;
    }

    const char* name = arg + 2;
    const char* eq = strchr(name, '=');
    const size_t len = eq ? (size_t)(eq - name) : strlen(name);
    const struct gka_option* opt = find_option(list, name, len, arg, err);
    if (!opt) return -1;

    const char* val = NULL;
    if (opt->type == GKA_OPTION_HELP) {
      if (eq) return gka_fail(err, "option '--%s' does not take any arguments", opt->name);
    } else if (eq) {
      val = eq + 1;
      if (val[0] == '\0')
        return gka_fail(err,
                        "the argument for option '--%s' should follow immediately after the "
                        "equal sign",
                        opt->name);
    } else {
      // The next argument is the value even if it starts with '-', so that
      // negative numbers work. Only "-h" is read as an option of its own.
      if (i + 1 >= argc || strcmp(argv[i + 1], "-h") == 0)
        return gka_fail(err, "the required argument for option '--%s' is missing", opt->name);
      val = argv[++i];
    }
    args[nr_args++] = (struct parsed_arg){opt, val};
  }
  return nr_args;
}

enum gka_cli_status gka_cli_parse(int argc, char** argv, const char* desc, const char* epilog,
                                  const struct gka_option_list* list) {
  const char* prog = argc > 0 ? argv[0] : "";
  struct gka_error err;
  bool want_help = false;
  bool seen[GKA_MAX_OPTIONS] = {false};

  struct parsed_arg* args = malloc((size_t)(argc > 0 ? argc : 1) * sizeof *args);
  if (!args) {
    fprintf(stderr, "Error: out of memory\n");
    return GKA_CLI_ERROR;
  }

  const int nr_args = tokenize(argc, argv, list, args, &err);
  if (nr_args < 0) goto err_usage;

  for (int i = 0; i < nr_args; ++i) {
    const struct gka_option* opt = args[i].opt;
    const size_t idx = (size_t)(opt - list->opts);
    if (seen[idx]) {
      gka_fail(&err, "option '--%s' cannot be specified more than once", opt->name);
      goto err_usage;
    }
    seen[idx] = true;
    if (opt->type == GKA_OPTION_HELP) {
      want_help = true;
    } else if (!convert_value(opt, args[i].val)) {
      gka_fail(&err, "the argument ('%s') for option '--%s' is invalid", args[i].val, opt->name);
      goto err_usage;
    }
  }
  free(args);

  if (want_help) {
    gka_cli_print_usage(stdout, prog, desc, list, epilog);
    return GKA_CLI_HELP;
  }
  return GKA_CLI_OK;

err_usage:
  free(args);
  fprintf(stderr, "Error: %s\n\n", err.msg);
  gka_cli_print_usage(stderr, prog, desc, list, epilog);
  return GKA_CLI_ERROR;
}

int gka_require_positive(const char* flag, long long val, struct gka_error* err) {
  if (val <= 0) return gka_fail(err, "%s must be positive", flag);
  return 0;
}

int gka_require_greater_than(const char* flag, int val, int bound, struct gka_error* err) {
  if (val <= bound) return gka_fail(err, "%s must be greater than %d", flag, bound);
  return 0;
}

int gka_require_in_open_interval(const char* flag, double val, double lo, double hi,
                                 struct gka_error* err) {
  if (val <= lo || val >= hi) return gka_fail(err, "%s must be in (%f, %f)", flag, lo, hi);
  return 0;
}
