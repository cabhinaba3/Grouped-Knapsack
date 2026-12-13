#ifndef GKA_SRC_CLI_H_
#define GKA_SRC_CLI_H_

#include <stddef.h>
#include <stdio.h>

#include "error.h"

// The "--flag VALUE" parser both binaries use, plus argument validators.
//
// Accepts "--name VALUE", "--name=VALUE", "-h", and any unambiguous prefix of
// a long name. Positional arguments, and everything after "--", are ignored.
// Giving an option twice is an error.

// What an option's dest points to.
enum gka_option_type {
  GKA_OPTION_HELP,    // no value and no dest
  GKA_OPTION_STRING,  // const char*, pointing into argv
  GKA_OPTION_INT,     // int
  GKA_OPTION_LLONG,   // long long
  GKA_OPTION_UINT64,  // uint64_t
  GKA_OPTION_DOUBLE,  // double, finite
};

struct gka_option {
  const char* name;  // without the leading "--"
  enum gka_option_type type;
  void* dest;            // left untouched unless the option is given
  const char* arg_name;  // shown in the usage text; NULL for --help
  const char* help;
};

#define GKA_MAX_OPTIONS 32

// Options in the order the usage text lists them. Start from {0}.
struct gka_option_list {
  struct gka_option opts[GKA_MAX_OPTIONS];
  size_t nr_opts;
};

void gka_add_option(struct gka_option_list* list, const char* name, enum gka_option_type type,
                    void* dest, const char* arg_name, const char* help);

// Prints "Usage: {prog} [OPTIONS]\n\n{desc}\nOptions:\n...",
// then epilog if non-empty.
void gka_cli_print_usage(FILE* fp, const char* prog, const char* desc,
                         const struct gka_option_list* list, const char* epilog);

enum gka_cli_status { GKA_CLI_OK, GKA_CLI_HELP, GKA_CLI_ERROR };

// Parses argv[1..argc) and writes the values into the options' dest. "-h"
// is the short form of a GKA_OPTION_HELP option. On GKA_CLI_ERROR the reason
// and usage text have already gone to stderr; on GKA_CLI_HELP the usage text
// has gone to stdout. Both mean "return from main now".
enum gka_cli_status gka_cli_parse(int argc, char** argv, const char* desc, const char* epilog,
                                  const struct gka_option_list* list);

// Argument validators; the error names the flag.
int gka_require_positive(const char* flag, long long val, struct gka_error* err);
int gka_require_greater_than(const char* flag, int val, int bound, struct gka_error* err);
// Fails unless lo < value < hi.
int gka_require_in_open_interval(const char* flag, double val, double lo, double hi,
                                 struct gka_error* err);

#endif  // GKA_SRC_CLI_H_
