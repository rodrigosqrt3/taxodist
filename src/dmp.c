/* Reader and name index of an NCBI taxdump (nodes.dmp, names.dmp,
 * merged.dmp). The files have millions of lines; building an R string for
 * each name takes tens of seconds, so the names stay in one block of bytes,
 * sorted and searched here, and only the strings that are returned become R
 * strings. */

#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <R.h>
#include <Rinternals.h>
#include "taxodist.h"

/* ---- Lines ---------------------------------------------------------------- */

typedef struct {
    FILE *f;
    char *buf;
    size_t cap, pos, end;
    int eof;
} reader_t;

static void reader_open(reader_t *r, SEXP path)
{
    r->f = fopen(R_ExpandFileName(translateChar(STRING_ELT(path, 0))), "rb");
    if (!r->f) error("cannot open the file");
    r->cap = (size_t) 1 << 20;
    r->buf = (char *) R_Calloc(r->cap, char);
    r->pos = r->end = 0;
    r->eof = 0;
}

static void reader_rewind(reader_t *r)
{
    rewind(r->f);
    r->pos = r->end = 0;
    r->eof = 0;
}

static void reader_close(reader_t *r)
{
    fclose(r->f);
    R_Free(r->buf);
}

/* Next non-blank line, without its terminator (valid until the next call);
 * 0 at the end of the file. */
static int next_line(reader_t *r, const char **line, size_t *len)
{
    for (;;) {
        char *nl = (char *) memchr(r->buf + r->pos, '\n', r->end - r->pos);
        if (nl || (r->eof && r->pos < r->end)) {
            const size_t stop = nl ? (size_t) (nl - r->buf) : r->end;
            size_t n = stop - r->pos;
            *line = r->buf + r->pos;
            r->pos = nl ? stop + 1 : stop;
            while (n > 0 && (*line)[n - 1] == '\r') n--;
            if (n == 0) continue;
            *len = n;
            return 1;
        }
        if (r->eof) return 0;
        /* No complete line in the buffer: keep the rest and read on. */
        const size_t rest = r->end - r->pos;
        memmove(r->buf, r->buf + r->pos, rest);
        r->pos = 0;
        r->end = rest;
        if (rest == r->cap) {
            r->cap *= 2;
            r->buf = (char *) R_Realloc(r->buf, r->cap, char);
        }
        const size_t got = fread(r->buf + r->end, 1, r->cap - r->end, r->f);
        r->end += got;
        if (got == 0) r->eof = 1;
    }
}

/* Fields of a line, separated by "\t|\t" (the line ends with "\t|"), without
 * the blanks around them: start and length of the first `max` fields; returns
 * how many there are. */
static int split_fields(const char *line, size_t len, int max,
                        const char **start, size_t *flen)
{
    int k = 0;
    size_t from = 0;
    if (len >= 2 && line[len - 2] == '\t' && line[len - 1] == '|') len -= 2;
    for (size_t i = 0; i <= len && k < max; i++) {
        const int sep = i + 2 < len && line[i] == '\t' && line[i + 1] == '|' &&
                        line[i + 2] == '\t';
        if (i == len || sep) {
            size_t a = from, b = i;
            while (a < b && (line[a] == ' ' || line[a] == '\t')) a++;
            while (b > a && (line[b - 1] == ' ' || line[b - 1] == '\t')) b--;
            start[k] = line + a;
            flen[k] = b - a;
            k++;
            from = i + 3;
            i += 2;
        }
    }
    return k;
}

static int is_field(const char *s, size_t n, const char *word)
{
    return strlen(word) == n && memcmp(s, word, n) == 0;
}

/* ---- Columns of a file ----------------------------------------------------- */

/* Reads a .dmp file into columns. `spec` has a code per field: 0 skips it,
 * 1 reads an integer, 2 a string. A line without a field gives NA or "", and
 * a field that is not a number gives NA. */
SEXP taxodist_dmp_read(SEXP path, SEXP spec)
{
    reader_t r;
    reader_open(&r, path);
    const int nspec = LENGTH(spec);
    const int *code = INTEGER(spec);
    const char **start = (const char **) R_alloc(nspec, sizeof(char *));
    size_t *flen = (size_t *) R_alloc(nspec, sizeof(size_t));
    const char *line;
    size_t len;

    R_xlen_t nrow = 0;
    while (next_line(&r, &line, &len)) nrow++;
    reader_rewind(&r);

    int ncol = 0;
    for (int j = 0; j < nspec; j++) ncol += code[j] > 0;
    SEXP out = PROTECT(allocVector(VECSXP, ncol));
    for (int j = 0, c = 0; j < nspec; j++) {
        if (code[j] > 0) {
            SET_VECTOR_ELT(out, c++, allocVector(code[j] == 1 ? INTSXP : STRSXP, nrow));
        }
    }

    R_xlen_t row = 0;
    while (next_line(&r, &line, &len)) {
        const int got = split_fields(line, len, nspec, start, flen);
        for (int j = 0, c = 0; j < nspec; j++) {
            if (code[j] == 0) continue;
            const int present = j < got;
            SEXP column = VECTOR_ELT(out, c++);
            if (code[j] == 1) {
                int value = NA_INTEGER;
                if (present && flen[j] > 0) {
                    char *end;
                    const long v = strtol(start[j], &end, 10);
                    if (end == start[j] + flen[j]) value = (int) v;
                }
                INTEGER(column)[row] = value;
            } else {
                SET_STRING_ELT(column, row, present
                    ? mkCharLenCE(start[j], (int) flen[j], CE_UTF8)
                    : R_BlankString);
            }
        }
        row++;
    }
    reader_close(&r);
    UNPROTECT(1);
    return out;
}

/* ---- Index of names ---------------------------------------------------------- */

typedef struct {
    size_t off;  /* of the name in the block of names */
    int id;
    int scientific;
} entry_t;

static const char *names_block;

static int fold(unsigned char c)
{
    return (c >= 'A' && c <= 'Z') ? c + 32 : c;
}

/* Comparison that ignores the case of the ASCII letters. */
static int fold_cmp(const char *a, const char *b)
{
    for (;; a++, b++) {
        const int ca = fold((unsigned char) *a), cb = fold((unsigned char) *b);
        if (ca != cb) return ca - cb;
        if (ca == 0) return 0;
    }
}

static int compare_entries(const void *a, const void *b)
{
    const entry_t *x = (const entry_t *) a, *y = (const entry_t *) b;
    const int c = fold_cmp(names_block + x->off, names_block + y->off);
    if (c != 0) return c;
    /* Equal names keep the order of the file, so the index is reproducible. */
    return (x->off > y->off) - (x->off < y->off);
}

static int has_non_ascii(const char *s, size_t n)
{
    for (size_t i = 0; i < n; i++) if ((unsigned char) s[i] >= 0x80) return 1;
    return 0;
}

static SEXP int_vector(const int *values, R_xlen_t n)
{
    SEXP out = PROTECT(allocVector(INTSXP, n));
    if (n > 0) memcpy(INTEGER(out), values, (size_t) n * sizeof(int));
    UNPROTECT(1);
    return out;
}

/* Names of names.dmp, but those of the classes in `ignored` (authorities,
 * type material), as a list of:
 *   id, scientific (0/1), off: of the names whose bytes are all ASCII, sorted
 *     by name without regard to the case of the letters; `off` locates each
 *     name in the block;
 *   block: the names (raw, each ended by a zero byte);
 *   wide_id, wide_scientific, wide_off: the names with a non-ASCII byte,
 *     located in the same block, which the caller handles. */
SEXP taxodist_dmp_names(SEXP path, SEXP ignored)
{
    reader_t r;
    reader_open(&r, path);
    const char *start[4];
    size_t flen[4];
    const char *line;
    size_t len;

    size_t block_cap = (size_t) 1 << 20, block_len = 0;
    char *block = (char *) R_Calloc(block_cap, char);
    size_t n_cap = 1024, n = 0, nw = 0;
    entry_t *entries = (entry_t *) R_Calloc(n_cap, entry_t);
    entry_t *wide = (entry_t *) R_Calloc(n_cap, entry_t);
    size_t wide_cap = n_cap;

    while (next_line(&r, &line, &len)) {
        if (split_fields(line, len, 4, start, flen) < 4) continue;
        int skip = 0;
        for (int k = 0; k < LENGTH(ignored); k++) {
            const char *word = CHAR(STRING_ELT(ignored, k));
            skip |= is_field(start[3], flen[3], word);
        }
        if (skip) continue;

        if (block_len + flen[1] + 1 > block_cap) {
            while (block_len + flen[1] + 1 > block_cap) block_cap *= 2;
            block = (char *) R_Realloc(block, block_cap, char);
        }
        entry_t e;
        e.off = block_len;
        e.id = (int) strtol(start[0], NULL, 10);
        e.scientific = is_field(start[3], flen[3], "scientific name");
        memcpy(block + block_len, start[1], flen[1]);
        block[block_len + flen[1]] = '\0';
        block_len += flen[1] + 1;

        if (has_non_ascii(start[1], flen[1])) {
            if (nw == wide_cap) {
                wide_cap *= 2;
                wide = (entry_t *) R_Realloc(wide, wide_cap, entry_t);
            }
            wide[nw++] = e;
        } else {
            if (n == n_cap) {
                n_cap *= 2;
                entries = (entry_t *) R_Realloc(entries, n_cap, entry_t);
            }
            entries[n++] = e;
        }
    }
    reader_close(&r);

    /* Offsets are ints; a names block of 2 GB cannot be tested here. */
    // # nocov start
    if (block_len > (size_t) INT_MAX) {
        R_Free(block);
        R_Free(entries);
        R_Free(wide);
        error("names.dmp is too large to index");
    }
    // # nocov end
    names_block = block;
    qsort(entries, n, sizeof(entry_t), compare_entries);

    int *id = (int *) R_alloc(n + 1, sizeof(int));
    int *scientific = (int *) R_alloc(n + 1, sizeof(int));
    int *off = (int *) R_alloc(n + 1, sizeof(int));
    for (size_t i = 0; i < n; i++) {
        id[i] = entries[i].id;
        scientific[i] = entries[i].scientific;
        off[i] = (int) entries[i].off;
    }
    int *wid = (int *) R_alloc(nw + 1, sizeof(int));
    int *wsci = (int *) R_alloc(nw + 1, sizeof(int));
    int *woff = (int *) R_alloc(nw + 1, sizeof(int));
    for (size_t i = 0; i < nw; i++) {
        wid[i] = wide[i].id;
        wsci[i] = wide[i].scientific;
        woff[i] = (int) wide[i].off;
    }

    SEXP out = PROTECT(allocVector(VECSXP, 7));
    SET_VECTOR_ELT(out, 0, int_vector(id, (R_xlen_t) n));
    SET_VECTOR_ELT(out, 1, int_vector(scientific, (R_xlen_t) n));
    SET_VECTOR_ELT(out, 2, int_vector(off, (R_xlen_t) n));
    SEXP raw = allocVector(RAWSXP, (R_xlen_t) block_len);
    SET_VECTOR_ELT(out, 3, raw);
    memcpy(RAW(raw), block, block_len);
    SET_VECTOR_ELT(out, 4, int_vector(wid, (R_xlen_t) nw));
    SET_VECTOR_ELT(out, 5, int_vector(wsci, (R_xlen_t) nw));
    SET_VECTOR_ELT(out, 6, int_vector(woff, (R_xlen_t) nw));
    R_Free(block);
    R_Free(entries);
    R_Free(wide);
    UNPROTECT(1);
    return out;
}

/* Strings of the block at the offsets `off` (NA where the offset is NA). */
SEXP taxodist_block_strings(SEXP block, SEXP off)
{
    const R_xlen_t m = XLENGTH(off);
    const char *bytes = (const char *) RAW(block);
    SEXP out = PROTECT(allocVector(STRSXP, m));
    for (R_xlen_t i = 0; i < m; i++) {
        const int o = INTEGER(off)[i];
        SET_STRING_ELT(out, i, o == NA_INTEGER
            ? NA_STRING : mkCharCE(bytes + o, CE_UTF8));
    }
    UNPROTECT(1);
    return out;
}

/* For each string of `keys` (ASCII), the first and last position (1-based) of
 * the names equal to it, without regard to the case of the letters, in the
 * sorted index: a list of two integer vectors, NA where there is none. */
SEXP taxodist_find_names(SEXP block, SEXP off, SEXP keys)
{
    const R_xlen_t n = XLENGTH(off), m = XLENGTH(keys);
    const char *bytes = (const char *) RAW(block);
    const int *offsets = INTEGER(off);
    SEXP first = PROTECT(allocVector(INTSXP, m));
    SEXP last = PROTECT(allocVector(INTSXP, m));

    for (R_xlen_t i = 0; i < m; i++) {
        const char *key = CHAR(STRING_ELT(keys, i));
        R_xlen_t lo = 0, hi = n;
        while (lo < hi) {  /* first name not before the key */
            const R_xlen_t mid = lo + (hi - lo) / 2;
            if (fold_cmp(bytes + offsets[mid], key) < 0) lo = mid + 1; else hi = mid;
        }
        const R_xlen_t from = lo;
        hi = n;
        while (lo < hi) {  /* first name after the key */
            const R_xlen_t mid = lo + (hi - lo) / 2;
            if (fold_cmp(bytes + offsets[mid], key) <= 0) lo = mid + 1; else hi = mid;
        }
        INTEGER(first)[i] = lo > from ? (int) (from + 1) : NA_INTEGER;
        INTEGER(last)[i] = lo > from ? (int) lo : NA_INTEGER;
    }
    SEXP out = PROTECT(allocVector(VECSXP, 2));
    SET_VECTOR_ELT(out, 0, first);
    SET_VECTOR_ELT(out, 1, last);
    UNPROTECT(3);
    return out;
}
