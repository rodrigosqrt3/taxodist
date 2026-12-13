#ifndef TAXODIST_H
#define TAXODIST_H

#include <Rinternals.h>

SEXP taxodist_dmp_read(SEXP path, SEXP spec);
SEXP taxodist_dmp_names(SEXP path, SEXP ignored);
SEXP taxodist_block_strings(SEXP block, SEXP off);
SEXP taxodist_find_names(SEXP block, SEXP off, SEXP keys);

#endif