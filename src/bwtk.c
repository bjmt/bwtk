/*
 *   bwtk: bigWig Toolkit
 *   Copyright (C) 2025  Benjamin Jean-Marie Tremblay
 *
 *   This program is free software: you can redistribute it and/or modify
 *   it under the terms of the GNU General Public License as published by
 *   the Free Software Foundation, either version 3 of the License, or
 *   (at your option) any later version.
 *
 *   This program is distributed in the hope that it will be useful,
 *   but WITHOUT ANY WARRANTY; without even the implied warranty of
 *   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *   GNU General Public License for more details.
 *
 *   You should have received a copy of the GNU General Public License
 *   along with this program.  If not, see <https://www.gnu.org/licenses/>.
 *
 */

#include <stdlib.h>
#include <stdint.h>
#include <inttypes.h>
#include <stdio.h>
#include <string.h>
#include <stdbool.h>
#include <ctype.h>
#include <errno.h>
#include <locale.h>
#include <math.h>
#include <signal.h>
#include <unistd.h>
#include "libBigWig/bigWig.h"
#include "ksort.h"
#include "kseq.h"
#include "khash.h"

#define BWTK_VERSION "1.9.0"
#define BWTK_YEAR "2026"

// common ----------------------------------------------------------------------

typedef struct {
    int64_t x, y;
} int64_t2;

KSTREAM_INIT(gzFile, gzread, 8192)
KHASH_MAP_INIT_STR(str_m, int64_t2)
KHASH_MAP_INIT_STR(len_m, int32_t)

#include <sys/resource.h>
static long peak_mem(void) {
  struct rusage r_mem;
  getrusage(RUSAGE_SELF, &r_mem);
#ifdef __linux__
  return r_mem.ru_maxrss * 1024;
#else
  return r_mem.ru_maxrss;
#endif
}

static void *calloc_or_die(size_t size, const char *func_name) {
  void *result = calloc(1, size);
  if (result == NULL) {
    fprintf(stderr, "[E::%s] Out of memory (requested %zu B).\n",
      func_name, size);
    exit(EXIT_FAILURE);
  }
  return result;
}
#define alloc(size) calloc_or_die((size), __func__)

static bool parse_double(const char *s, double *out) {
    char *end;
    errno = 0;
    double v = strtod(s, &end);
    if (end == s || *end != '\0' || errno == ERANGE) return false;
    *out = v;
    return true;
}

// Strict coordinate parse: digits only, no trailing characters, must fit in a uint32_t.
static bool parse_u32(const char *s, uint32_t *out) {
    if (!*s) return false;
    uint64_t v = 0;
    for (; *s; s++) {
        if (*s < '0' || *s > '9') return false;
        v = v * 10 + (uint64_t) (*s - '0');
        if (v > UINT32_MAX) return false;
    }
    *out = (uint32_t) v;
    return true;
}

// Anything strtof() accepts with nothing trailing (out-of-range gives inf or 0, like sscanf did).
static bool parse_float(const char *s, float *out) {
    // Fast path for whole numbers of up to 7 digits (e.g. "12" or "-3.00"), which a float holds exactly.
    const char *c = s + (*s == '-');
    int32_t n = 0, nd = 0;
    while (*c >= '0' && *c <= '9' && nd < 8) n = n * 10 + (*c++ - '0'), nd++;
    if (nd && nd < 8 && *c == '.' && c[1]) for (c++; *c == '0'; c++);
    if (nd && nd < 8 && *c == '\0') {
        *out = *s == '-' ? -(float) n : (float) n;
        return true;
    }
    char *end;
    float v = strtof(s, &end);
    if (end == s || *end != '\0') return false;
    *out = v;
    return true;
}

// Same characters as isspace() in the C locale, without the locale lookup.
static inline bool is_space(const char c) {
    return c == ' ' || (c >= '\t' && c <= '\r');
}

// Split a line in place on whitespace into at most max fields, returning how many were found.
static int split_fields(char *s, char **fields, const int max) {
    int n = 0;
    while (n < max) {
        while (*s && is_space(*s)) s++;
        if (*s == '\0') break;
        fields[n++] = s;
        while (*s && !is_space(*s)) s++;
        if (*s) *s++ = '\0';
    }
    return n;
}

// Read whitespace then a uint32_t ending in whitespace, as parse_u32() would after split_fields(); NULL if it doesn't fit that.
static inline char *scan_u32(char *p, uint32_t *out) {
    while (is_space(*p)) p++;
    const char *d = p;
    uint64_t v = 0;
    while (*p >= '0' && *p <= '9') {
        v = v * 10 + (uint64_t) (*p++ - '0');
        if (v > UINT32_MAX) return NULL;
    }
    if (p == d || !is_space(*p)) return NULL;
    *out = (uint32_t) v;
    return p;
}

// One-pass parse of a plain "chrom start end value" line (same result as split_fields() + parse_*()); false and untouched otherwise.
static bool parse_bg_line(char *s, char **chrom, size_t *chrom_len, uint32_t *start, uint32_t *end, float *val) {
    char *p = s;
    while (is_space(*p)) p++;
    if (*p == '\0' || *p == '#' || *p == 't' || *p == 'b') return false;
    char *c = p;
    while (*p && !is_space(*p)) p++;
    char *c_end = p;
    if (!*p || !(p = scan_u32(p, start)) || !(p = scan_u32(p, end))) return false;
    while (is_space(*p)) p++;
    char *v = p;
    while (*p && !is_space(*p)) p++;
    if (p == v) return false;
    const char saved = *p;
    *p = '\0';
    if (!parse_float(v, val)) {
        *p = saved;
        return false;
    }
    *c_end = '\0';
    *chrom = c;
    *chrom_len = (size_t) (c_end - c);
    return true;
}

static bool is_header_line(const char *first_field) {
    if (first_field[0] != 't' && first_field[0] != 'b') return false;
    return strcmp(first_field, "track") == 0 || strcmp(first_field, "browser") == 0;
}

// Print any NaN as "nan": glibc prints a NaN with its sign bit set (e.g. from 0/0) as "-nan".
static inline double pnan(const double x) {
    return isnan(x) ? (double) NAN : x;
}

// NaN-aware equality, so runs of NaN still collapse into one interval.
static inline bool same_val(const float a, const float b) {
    return a == b || (isnan(a) && isnan(b));
}

#ifndef kroundup32
#define kroundup32(x) (--(x), (x)|=(x)>>1, (x)|=(x)>>2, (x)|=(x)>>4, (x)|=(x)>>8, (x)|=(x)>>16, ++(x))
#endif

#define min(a, b) ((a) > (b) ? (b) : (a))
#define max(a, b) ((a) < (b) ? (b) : (a))

// Increasing this value only increases the memory usage without actually speeding
// anything up.
#define BW_ITERATOR_CHUNKS 5

static bigWigFile_t *open_bw_input(char *path, const char *cmd) {
    if (!bwIsBigWig(path, NULL)) {
        fprintf(stderr, "[E::%s] Not a bigWig file: '%s'\n", cmd, path);
        return NULL;
    }
    bigWigFile_t *bw = bwOpen(path, NULL, "r");
    if (!bw) {
        fprintf(stderr, "[E::%s] Unable to open bigWig: '%s'\n", cmd, path);
        return NULL;
    }
    if (!bw->cl || !bw->cl->nKeys) {
        fprintf(stderr, "[E::%s] bigWig has no chromosomes: '%s'\n", cmd, path);
        bwClose(bw);
        return NULL;
    }
    return bw;
}

static FILE *open_text_output(const char *path, const char *cmd) {
    FILE *f = strcmp(path, "-") ? fopen(path, "w") : fdopen(1, "w");
    if (f == NULL) {
        fprintf(stderr, "[E::%s] Unable to open file (-o): %s\n", cmd, strerror(errno));
    }
    return f;
}

// Close a text output after an error, deleting it unless it is stdout.
static void abort_text_output(FILE *f, const char *path) {
    fclose(f);
    if (strcmp(path, "-")) unlink(path);
}

// value transforms ------------------------------------------------------------

// Shared by bg2bw, adjust, merge and compare, applied as add -> multiply -> log10 -> trim (max, then min) -> step.
typedef struct {
    float add, mult, trim, floor, step, scale;
    bool do_log10, use_trim, use_floor, use_scale;
    int64_t n_bad_log10;
} transform_t;

#define TRANSFORM_OPTS "a:m:lt:T:s:"
#define TRANSFORM_HELP \
    "    -a    Add this value to scores [0]\n" \
    "    -m    Multiply scores by this value [1]\n" \
    "    -l    log10-transform scores\n" \
    "    -t    Trim values above this max [Inf]\n" \
    "    -T    Trim values below this min [-Inf]\n" \
    "    -s    Round scores to the nearest multiple of this value [0]\n"

static void transform_init(transform_t *t) {
    memset(t, 0, sizeof(*t));
    t->mult = 1.0f;
}

// Returns 1 if opt was a transform option, 0 if not, and -1 on a bad argument (already reported).
static int parse_transform_opt(transform_t *t, const int opt, const char *arg, const char *cmd) {
    double tmp;
    switch (opt) {
        case 'l':
            t->do_log10 = true;
            return 1;
        case 'a': case 'm': case 't': case 'T': case 's':
            break;
        default:
            return 0;
    }
    if (!parse_double(arg, &tmp) || (opt == 's' && tmp < 0.0)) {
        fprintf(stderr, "[E::%s] Unable to parse '-%c': %s\n", cmd, opt, arg);
        return -1;
    }
    switch (opt) {
        case 'a':
            t->add = (float) tmp;
            break;
        case 'm':
            if (tmp == 0.0) {
                fprintf(stderr, "[E::%s] '-m' must be nonzero\n", cmd);
                return -1;
            }
            t->mult = (float) tmp;
            break;
        case 't':
            t->use_trim = true;
            t->trim = (float) tmp;
            break;
        case 'T':
            t->use_floor = true;
            t->floor = (float) tmp;
            break;
        case 's':
            t->step = (float) tmp;
            break;
    }
    return 1;
}

// Returns nonzero (already reported) if the options can't work together.
static int transform_check(const transform_t *t, const char *cmd) {
    if (t->use_trim && t->use_floor && t->floor > t->trim) {
        fprintf(stderr, "[E::%s] -T can't be larger than -t\n", cmd);
        return 1;
    }
    return 0;
}

static inline float apply_transform(transform_t *t, float val) {
    if (t->use_scale) val *= t->scale;
    val += t->add;
    val *= t->mult;
    if (t->do_log10) {
        if (!(val > 0.0f)) t->n_bad_log10++;
        val = log10f(val);
    }
    // Plain comparisons so NaN stays NaN (min()/max() would replace it with the cutoff).
    if (t->use_trim && val > t->trim) val = t->trim;
    if (t->use_floor && val < t->floor) val = t->floor;
    if (t->step != 0.0f) val = roundf(val / t->step) * t->step;
    return val;
}

static void transform_report(const transform_t *t, const char *cmd) {
    if (t->n_bad_log10) {
        fprintf(stderr, "[W::%s] log10 was applied to %"PRId64" value(s) <= 0 or NaN, "
                "producing -inf/NaN (consider adding a pseudocount with -a)\n",
                cmd, t->n_bad_log10);
    }
}

// output ----------------------------------------------------------------------

// Output for bg2bw/adjust/merge: a bigWig, a gzipped bedGraph, or a bedGraph on stdout ('-').
typedef struct {
    const char *cmd;
    char *path;
    bool bg, to_stdout;
    bigWigFile_t *bw;
    gzFile gz;
    FILE *f;
} output_t;

static int output_open(output_t *o, const char *cmd, char *path, const bool bg) {
    memset(o, 0, sizeof(*o));
    o->cmd = cmd;
    o->path = path;
    o->bg = bg;
    if (!bg) {
        o->bw = bwOpen(path, NULL, "w");
        if (!o->bw) {
            fprintf(stderr, "[E::%s] Unable to create output (-o) '%s'\n", cmd, path);
            return 1;
        }
    } else if (strcmp(path, "-") == 0) {
        o->to_stdout = true;
        o->f = fdopen(1, "w");
        if (o->f == NULL) {
            fprintf(stderr, "[E::%s] Failed to fdopen stdout: %s\n", cmd, strerror(errno));
            return 1;
        }
    } else {
        // Level 4 is about twice as fast as the default (6) for under 1% larger bedGraph files.
        o->gz = gzopen(path, "wb4");
        if (o->gz == NULL) {
            fprintf(stderr, "[E::%s] Failed to open file '%s': %s\n", cmd, path, strerror(errno));
            return 1;
        }
    }
    return 0;
}

static int output_write_header(output_t *o, char **chroms, uint32_t *lens, const int64_t n) {
    if (o->bg) return 0;
    if (bwCreateHdr(o->bw, 10)) {  // Lowering this value doesn't lower mem usage in bwClose()
        fprintf(stderr, "[E::%s] Failed to init output bigWig header\n", o->cmd);
        return 1;
    }
    o->bw->cl = bwCreateChromList((const char * const *) chroms, lens, n);
    if (!o->bw->cl) {
        fprintf(stderr, "[E::%s] Failed to create output bigWig chrom list\n", o->cmd);
        return 1;
    }
    if (bwWriteHdr(o->bw)) {
        fprintf(stderr, "[E::%s] Failed to write output bigWig header\n", o->cmd);
        return 1;
    }
    return 0;
}

static int output_close(output_t *o) {
    if (!o->bg) {
        // bwClose() also builds the zoom levels (the slow part for large outputs).
        bwClose(o->bw);
        o->bw = NULL;
    } else if (o->to_stdout) {
        int ret = fclose(o->f);
        o->f = NULL;
        if (ret != 0) {
            fprintf(stderr, "[E::%s] Failed to close output stream: %s\n", o->cmd, strerror(errno));
            return 1;
        }
    } else {
        int ret = gzclose(o->gz);
        o->gz = NULL;
        if (ret != Z_OK) {
            fprintf(stderr, "[E::%s] Failed to close output file '%s'\n", o->cmd, o->path);
            return 1;
        }
    }
    return 0;
}

// Close and delete the output, so a failed run never leaves a half-written file.
static void output_abort(output_t *o) {
    if (!o->bg) {
        if (o->bw) {
            bwClose(o->bw);
            o->bw = NULL;
            unlink(o->path);
        }
    } else if (o->to_stdout) {
        if (o->f) fclose(o->f);
        o->f = NULL;
    } else if (o->gz) {
        gzclose(o->gz);
        o->gz = NULL;
        unlink(o->path);
    }
}

// Buffered intervals; touching intervals with the same value are merged as they are pushed.
#define RANGES_MEM      8192

typedef struct {
    int m, n, times_added;
    const char *cur;
    char **chrom;
    uint32_t *start, *end;
    float *val;
} ranges_t;

static ranges_t *ranges_new(void) {
    ranges_t *r = alloc(sizeof(ranges_t));
    r->m = RANGES_MEM;
    r->chrom = alloc(sizeof(char *) * r->m);
    r->start = alloc(sizeof(uint32_t) * r->m);
    r->end = alloc(sizeof(uint32_t) * r->m);
    r->val = alloc(sizeof(float) * r->m);
    return r;
}

static void ranges_free(ranges_t *r) {
    if (!r) return;
    free(r->chrom);
    free(r->start);
    free(r->end);
    free(r->val);
    free(r);
}

// Write the decimal digits of v at w, returning the end.
static inline char *put_u32(char *w, uint32_t v) {
    char tmp[10];
    int n = 0;
    do tmp[n++] = (char) ('0' + v % 10); while (v /= 10);
    while (n) *w++ = tmp[--n];
    return w;
}

// Write len bytes to a bedGraph output (stdout or gzip).
static void output_write(output_t *o, const char *s, size_t len) {
    if (!len) return;
    if (o->to_stdout) fwrite(s, 1, len, o->f);
    else gzwrite(o->gz, s, (unsigned) len);
}

static void ranges_flush(output_t *o, ranges_t *r) {
    if (!r->n) return;
    if (!o->bg) {
        // bwAppendIntervals() is only valid once bwAddIntervals() has started the chromosome.
        if (r->times_added == 0) {
            bwAddIntervals(o->bw, (const char * const *) r->chrom, r->start, r->end, r->val, r->n);
        } else {
            bwAppendIntervals(o->bw, r->start, r->end, r->val, r->n);
        }
        r->times_added++;
    } else {
        // Lines are built in one buffer and written in large chunks rather than one printf per line.
        char buf[1 << 16];
        size_t used = 0, clen = 0;
        const char *last_chrom = NULL;
        for (int i = 0; i < r->n; i++) {
            if (r->chrom[i] != last_chrom) {
                last_chrom = r->chrom[i];
                clen = strlen(last_chrom);
            }
            // Chrom, two coordinates, "%g" of a float and the separators.
            size_t need = clen + 48;
            if (used + need > sizeof buf) {
                output_write(o, buf, used);
                used = 0;
            }
            if (need > sizeof buf) {
                output_write(o, last_chrom, clen);
                used = (size_t) snprintf(buf, sizeof buf, "\t%"PRIu32"\t%"PRIu32"\t%g\n", r->start[i], r->end[i], pnan(r->val[i]));
                continue;
            }
            char *w = buf + used;
            memcpy(w, last_chrom, clen);
            w += clen;
            *w++ = '\t';
            w = put_u32(w, r->start[i]);
            *w++ = '\t';
            w = put_u32(w, r->end[i]);
            w += snprintf(w, 32, "\t%g\n", pnan(r->val[i]));
            used = (size_t) (w - buf);
        }
        output_write(o, buf, used);
    }
    r->n = 0;
}

// A new chromosome is detected by a change of chrom pointer, so it must be stable per chromosome.
static inline void ranges_push(output_t *o, ranges_t *r, char *chrom,
        const uint32_t start, const uint32_t end, const float val) {
    if (chrom != r->cur) {
        ranges_flush(o, r);
        r->times_added = 0;
        r->cur = chrom;
    } else if (r->n && r->end[r->n - 1] == start && same_val(r->val[r->n - 1], val)) {
        r->end[r->n - 1] = end;
        return;
    }
    if (r->n == r->m) ranges_flush(o, r);
    r->chrom[r->n] = chrom;
    r->start[r->n] = start;
    r->end[r->n] = end;
    r->val[r->n++] = val;
}

// chrom sizes -----------------------------------------------------------------

#define CHROMSIZES_MEM   128

typedef struct {
    int m, n;
    char **chroms;
    uint32_t *sizes;
} chromSizes_t;

static void initChromSizes(chromSizes_t *cs, const int m) {
    cs->m = m;
    cs->chroms = alloc(sizeof(char *) * cs->m);
    cs->sizes = alloc(sizeof(uint32_t) * cs->m);
}

static void freeChromSizes(chromSizes_t *cs) {
    if (!cs) return;
    for (int i = 0; i < cs->n; i++) free(cs->chroms[i]);
    free(cs->chroms);
    free(cs->sizes);
    free(cs);
}

static void addChromSize(chromSizes_t *cs, const char *chrom, const uint32_t size) {
    if (cs->n == cs->m) {
        cs->m = cs->m ? cs->m * 2 : CHROMSIZES_MEM;
        char **tmp_chroms = realloc(cs->chroms, sizeof(char *) * cs->m);
        uint32_t *tmp_sizes = realloc(cs->sizes, sizeof(uint32_t) * cs->m);
        if (tmp_chroms == NULL || tmp_sizes == NULL) {
            fprintf(stderr, "[E::addChromSize] Out of memory\n");
            exit(EXIT_FAILURE);
        }
        cs->chroms = tmp_chroms;
        cs->sizes = tmp_sizes;
    }
    cs->chroms[cs->n] = strdup(chrom);
    cs->sizes[cs->n++] = size;
}

// BED -------------------------------------------------------------------------

// Some BED handling code adapted from HTSlib/bedidx.c

#define LIDX_SHIFT 13

typedef struct {
    uint32_t beg, end;
    char strand;
    int64_t namei;
} bedItem_t;

static inline int lt_bedItem(bedItem_t a, bedItem_t b) {
    if (a.beg == b.beg) return a.end < b.end;
    return a.beg < b.beg;
}
KSORT_INIT_STATIC(bedItem_t, bedItem_t, lt_bedItem)

typedef struct {
    int n, m;
    bedItem_t *a;
    int *idx;
    int filter;
} bedList_t;
KHASH_MAP_INIT_STR(bedHash, bedList_t)

typedef struct {
    int64_t n;
    uint32_t size;
    int n_names, m_names;
    char **names;
    kh_bedHash_t *data;
} bed_t;

#define BED_INIT_ROWS 1024

static char *range_name(const char *chrom, const uint32_t beg, const uint32_t end) {
    int len = snprintf(NULL, 0, "%s:%"PRIu32"-%"PRIu32, chrom, beg, end);
    char *s = alloc(len + 1);
    snprintf(s, len + 1, "%s:%"PRIu32"-%"PRIu32, chrom, beg, end);
    return s;
}

// Get or create a chromosome's range list (copy_key false: the hash borrows the chrom string).
static bedList_t *bed_chrom_list(kh_bedHash_t *h, char *chrom, const bool copy_key) {
    khint_t k = kh_get(bedHash, h, chrom);
    if (k == kh_end(h)) {
        int ret;
        char *key = copy_key ? strdup(chrom) : chrom;
        if (key == NULL) return NULL;
        k = kh_put(bedHash, h, key, &ret);
        if (ret == -1) {
            if (copy_key) free(key);
            return NULL;
        }
        memset(&kh_val(h, k), 0, sizeof(bedList_t));
    }
    return &kh_val(h, k);
}

static bool bed_list_push(bedList_t *p, const uint32_t beg, const uint32_t end,
        const char strand, const int64_t namei) {
    if (p->n == p->m) {
        p->m = p->m ? p->m << 1 : 4;
        bedItem_t *new_a = realloc(p->a, p->m * sizeof(p->a[0]));
        if (NULL == new_a) return false;
        p->a = new_a;
    }
    p->a[p->n].beg = beg;
    p->a[p->n].end = end;
    p->a[p->n].strand = strand;
    p->a[p->n++].namei = namei;
    return true;
}

static void freeBED(bed_t *bed, const bool owns_names, const bool owns_keys) {
    if (!bed) return;
    if (owns_names) {
        for (int i = 0; i < bed->n_names; i++) free(bed->names[i]);
    }
    free(bed->names);
    if (bed->data) {
        khint_t k;
        for (k = kh_begin(bed->data); k != kh_end(bed->data); k++) {
            if (kh_exist(bed->data, k)) {
                if (owns_keys) free((char *) kh_key(bed->data, k));
                free(kh_val(bed->data, k).a);
                free(kh_val(bed->data, k).idx);
            }
        }
        kh_destroy(bedHash, bed->data);
    }
    free(bed);
}

// Strand-aware resize to size bp (centre, left or right anchored); the start is clipped at 0.
static void resize_range(uint32_t *beg_p, uint32_t *end_p, const char strand,
        const uint32_t size, const bool resize_left, const bool resize_right) {
    uint32_t beg = *beg_p, end = *end_p;
    uint32_t up = size / 2;
    uint32_t down = size / 2 + size % 2;
    if (!resize_left && !resize_right) {
        uint32_t range_size = end - beg;
        beg += range_size / 2;
        end -= range_size / 2;
        if (strand == '-') {
            beg += range_size % 2;
            beg = down > beg ? 0 : beg - down;
            end += up;
        } else {
            end -= range_size % 2;
            beg = up > beg ? 0 : beg - up;
            end += down;
        }
    } else if (resize_left) {
        if (strand == '-') {
            beg = down > end ? 0 : end - down;
            end += up;
        } else {
            end = beg + down;
            beg = up > beg ? 0 : beg - up;
        }
    } else {
        if (strand == '-') {
            end = beg + 1;
            beg = down > end ? 0 : end - down;
            end = end + up;
        } else {
            beg = end - 1;
            end = beg + down;
            beg = up > beg ? 0 : beg - up;
        }
    }
    *beg_p = beg;
    *end_p = end;
}

static bed_t *readBED(const char *fn, const bool constant_size, const uint32_t size, const bool resize_left, const bool resize_right) {
    bed_t *bed = alloc(sizeof(bed_t));
    bed->m_names = BED_INIT_ROWS;
    bed->names = alloc(sizeof(char *) * bed->m_names);
    kh_bedHash_t *h = kh_init(bedHash);
    gzFile fp;
    kstream_t *ks = NULL;
    int dret;
    unsigned int line = 0, save_errno;
    kstring_t str = { 0, 0, NULL };

    if (NULL == h) {
        fprintf(stderr, "[E::readBED] Out of memory\n");
        return NULL;
    }
    fp = strcmp(fn, "-")? gzopen(fn, "r") : gzdopen(fileno(stdin), "r");
    if (fp == 0) {
        fprintf(stderr, "[E::readBED] Unable to open BED file (-b)\n");
        return NULL;
    }
    ks = ks_init(fp);
    if (NULL == ks) {
        fprintf(stderr, "[E::readBED] Error opening BED file (-b)\n");
        goto fail;
    }
    int ks_len;
    uint32_t prev_size = -1;
    int64_t name_index = 0;
    while ((ks_len = ks_getuntil(ks, KS_SEP_LINE, &str, &dret)) >= 0) {
        line++;
        if (ks_len == 0) continue;

        // chrom, start, end, name, score, strand
        char *f[6];
        int nf = split_fields(str.s, f, 6);
        if (nf == 0 || f[0][0] == '#' || is_header_line(f[0])) continue;

        char *ref = f[0];
        uint32_t beg = 0, end = 0;
        if (nf < 2 || !parse_u32(f[1], &beg) || (nf >= 3 && !parse_u32(f[2], &end))) {
            fprintf(stderr, "[E::readBED] Parse error reading \"%s\" at line %u\n", fn, line);
            errno = 0;
            goto fail;
        }
        if (nf == 2) {
            // A lone position is 1-based, as in HTSlib region lists.
            if (beg == 0) {
                fprintf(stderr, "[E::readBED] Parse error reading \"%s\" at line %u : "
                        "single positions are 1-based\n", fn, line);
                errno = 0;
                goto fail;
            }
            end = beg--;
        }
        if (end < beg) {
            fprintf(stderr,
                    "[E::readBED] Parse error reading \"%s\" at line %u : "
                    "end (%"PRIu32") must not be less "
                    "than start (%"PRIu32")\n",
                    fn, line, end, beg);
            errno = 0;
            goto fail;
        }
        char strand = nf >= 6 ? f[5][0] : '.';
        const char *name = (nf >= 4 && strcmp(f[3], ".") != 0) ? f[3] : NULL;

        bedList_t *p = bed_chrom_list(h, ref, true);
        if (p == NULL) {
            fprintf(stderr, "[E::readBED] Out of memory\n");
            goto fail;
        }

        if (size) {
            resize_range(&beg, &end, strand, size, resize_left, resize_right);
        } else if (constant_size) {
            if (prev_size == (uint32_t) -1) {
                prev_size = end - beg;
            } else if (prev_size != (end - beg)) {
                fprintf(stderr, "[E::readBED] Ranges are not equal size, use -s\n");
                goto fail;
            }
        }
        if (bed->n_names == bed->m_names) {
            bed->m_names *= 2;
            char **tmp_names = realloc(bed->names, bed->m_names * sizeof(char *));
            if (tmp_names == NULL) {
                fprintf(stderr, "[E::readBED] Out of memory\n");
                errno = 0;
                goto fail;
            }
            bed->names = tmp_names;
        }
        bed->names[bed->n_names++] = name ? strdup(name) : range_name(ref, beg, end);

        if (!bed_list_push(p, beg, end, strand, name_index++)) {
            fprintf(stderr, "[E::readBED] Out of memory\n");
            goto fail;
        }
        bed->n++;
    }
    if (!bed->n) {
        fprintf(stderr, "[E::readBED] Found 0 ranges in BED file\n");
        goto fail;
    }
    if (size) {
        bed->size = size;
    } else if (constant_size) {
        bed->size = prev_size;
    }

    if (gzclose(fp) != Z_OK) {
        fp = NULL;
        fprintf(stderr, "[E::readBED] Error closing BED file (-b)\n");
        goto fail;
    }
    ks_destroy(ks);
    free(str.s);
    bed->data = h;
    return bed;
 fail:
    save_errno = errno;
    if (ks) ks_destroy(ks);
    if (fp) gzclose(fp);
    free(str.s);
    errno = save_errno;
    return NULL;
}

// Whole chromosomes (tid < 0) or one range, borrowing bw->cl->chrom: free with freeBED(bed, false, false).
static bed_t *bed_from_bigwig(const bigWigFile_t *bw, const int64_t tid,
        const uint32_t beg, const uint32_t end) {
    bed_t *bed = alloc(sizeof(bed_t));
    bed->data = kh_init(bedHash);
    int64_t first = tid < 0 ? 0 : tid;
    int64_t last = tid < 0 ? bw->cl->nKeys : tid + 1;
    bed->n_names = bed->m_names = (int) (last - first);
    bed->names = alloc(sizeof(char *) * bed->n_names);
    for (int64_t i = first; i < last; i++) {
        char *chrom = bw->cl->chrom[i];
        bedList_t *p = bed_chrom_list(bed->data, chrom, false);
        if (p == NULL || !bed_list_push(p, tid < 0 ? 0 : beg,
                    tid < 0 ? bw->cl->len[i] : end, '.', i - first)) {
            fprintf(stderr, "[E::bed_from_bigwig] Out of memory\n");
            exit(EXIT_FAILURE);
        }
        bed->names[i - first] = chrom;
        bed->n++;
    }
    return bed;
}

// Parts of each bigWig chromosome not covered by excl (sorted and unified), borrowing bw->cl->chrom.
static bed_t *bed_complement(const bigWigFile_t *bw, kh_bedHash_t *excl) {
    bed_t *bed = alloc(sizeof(bed_t));
    bed->data = kh_init(bedHash);
    for (int64_t i = 0; i < bw->cl->nKeys; i++) {
        char *chrom = bw->cl->chrom[i];
        uint32_t len = bw->cl->len[i], pos = 0;
        bedList_t *p = bed_chrom_list(bed->data, chrom, false);
        bool ok = p != NULL;
        khint_t k = kh_get(bedHash, excl, chrom);
        if (ok && k != kh_end(excl)) {
            bedList_t *x = &kh_val(excl, k);
            for (int j = 0; ok && j < x->n && pos < len; j++) {
                if (x->a[j].beg > pos) ok = bed_list_push(p, pos, min(x->a[j].beg, len), '.', -1);
                pos = max(pos, x->a[j].end);
            }
        }
        if (ok && pos < len) ok = bed_list_push(p, pos, len, '.', -1);
        if (!ok) {
            fprintf(stderr, "[E::bed_complement] Out of memory\n");
            exit(EXIT_FAILURE);
        }
        bed->n += p->n;
    }
    return bed;
}

static int *bed_index_core(int n, bedItem_t *a) {
    int i, j, l, *idx, *new_idx;
    l = 0; idx = 0;
    for (i = 0; i < n; ++i) {
        uint32_t beg, end;
        beg = a[i].beg >> LIDX_SHIFT; end = a[i].end >> LIDX_SHIFT;
        if (l < end + 1) {
            int old_l = l;
            l = end + 1;
            kroundup32(l);
            new_idx = realloc(idx, l * sizeof(*idx));
            if (!new_idx) {
                free(idx);
                return NULL;
            }
            idx = new_idx;

            for (j = old_l; j < l; ++j)
                idx[j] = -1;
        }

        for (j = beg; j < end+1; ++j)
            if (idx[j] < 0)
                idx[j] = i;
    }
    return idx;
}

static void bed_index(kh_bedHash_t *h) {
    khint_t k;
    for (k = 0; k < kh_end(h); ++k) {
        if (kh_exist(h, k)) {
            bedList_t *p = &kh_val(h, k);
            if (p->idx) free(p->idx);
            ks_introsort(bedItem_t, p->n, p->a);
            p->idx = bed_index_core(p->n, p->a);
        }
    }
}

// Merge overlapping ranges (input must be sorted with bed_index()).
static int64_t bed_unify(kh_bedHash_t *h) {

    int64_t total_n = 0;
    int j, new_n;
    bedList_t *p;

    for (khint_t i = kh_begin(h); i < kh_end(h); i++) {
        if (!kh_exist(h,i) || !(p = &kh_val(h,i)) || !(p->n))
            continue;

        for (new_n = 0, j = 1; j < p->n; j++) {
            if (p->a[new_n].end < p->a[j].beg) {
                p->a[++new_n] = p->a[j];
            } else if (p->a[new_n].end < p->a[j].end) {
                p->a[new_n].end = p->a[j].end;
            }
        }

        p->n = ++new_n;

        for (int k = 0; k < p->n; k++) {
          p->a[k].strand = '.';
          p->a[k].namei = -1;
        }
        total_n += (int64_t) p->n;
    }
    return total_n;
}

// ranges ----------------------------------------------------------------------

// Some more code adapted from HTSlib:

static inline uint64_t pushDigit(uint64_t i, char c) {
    // ensure subtraction occurs first, avoiding overflow for >= MAX-48 or so
    int digit = c - '0';
    return 10 * i + digit;
}

static uint32_t parseDecimal(const char *str, char **strend) {
    uint64_t n = 0;
    int digits = 0, decimals = 0, e = 0, lost = 0;
    char sign = '+', esign = '+';
    const char *s, *str_orig = str;

    while (isspace((unsigned char) *str)) str++;
    s = str;

    if (*s == '+' || *s == '-') sign = *s++;
    while (*s)
        if (isdigit((unsigned char) *s)) digits++, n = pushDigit(n, *s++);
        else if (*s == ',') s++;
        else break;

    if (*s == '.') {
        s++;
        while (isdigit((unsigned char) *s)) decimals++, digits++, n = pushDigit(n, *s++);
    }

    switch (*s) {
        case 'e': case 'E':
            s++;
            if (*s == '+' || *s == '-') esign = *s++;
            while (isdigit((unsigned char) *s)) e = pushDigit(e, *s++);
            if (esign == '-') e = -e;
            break;

        case 'k': case 'K': e += 3; s++; break;
        case 'm': case 'M': e += 6; s++; break;
        case 'g': case 'G': e += 9; s++; break;
    }

    e -= decimals;
    while (e > 0) n *= 10, e--;
    while (e < 0) lost += n % 10, n /= 10, e++;

    if (lost > 0) {
        fprintf(stderr, "[E::parseDecimal] Discarding fractional part of %.*s", (int)(s - str), str);
    }

    if (strend) {
        // Set to the original input str pointer if not valid number syntax
        *strend = (digits > 0)? (char *)s : (char *)str_orig;
    } else if (digits == 0) {
        fprintf(stderr, "[E::parseDecimal] Invalid numeric value %.8s[truncated]", str);
    } else if (*s) {
        fprintf(stderr, "[E::parseDecimal] Ignoring unknown characters after %.*s[%s]", (int)(s - str), str, s);
    }

    if (n >= 0xFFFFFFFF) {
        fprintf(stderr, "[E::parseDecimal] Coordinate value exceeds uint32_t limit: %" PRIu64 "\n", n);
        return (uint32_t) -1;
    }
    return (sign == '+')? (uint32_t) n : (uint32_t) -n;
}

static uint32_t parseSingleRange(const char *s, const bigWigFile_t *bw, uint32_t *beg, uint32_t *end) {
    char *hyphen;
    /* work on a copy so we don't mutate the caller's argv string */
    char *buf = strdup(s);
    if (!buf) {
        fprintf(stderr, "[E::parseSingleRange] Out of memory\n");
        return (uint32_t) -1;
    }
    char *colon = strrchr(buf, ':');
    uint32_t tid = (uint32_t) -1;
    if (colon == NULL) {
        tid = bwGetTid(bw, buf);
        if (tid == (uint32_t) -1) {
            fprintf(stderr, "[E::parseSingleRange] Could not find sequence name in bigWig: '%s'\n", s);
            free(buf);
            return (uint32_t) -1;
        }
        *beg = 0; *end = bw->cl->len[tid];
        free(buf);
        return tid;
    }
    *colon = '\0';
    tid = bwGetTid(bw, buf);
    if (tid == (uint32_t) -1) {
        fprintf(stderr, "[E::parseSingleRange] Could not find sequence name in bigWig: '%s'\n", s);
        free(buf);
        return (uint32_t) -1;
    }

    uint32_t raw_beg = parseDecimal(colon+1, &hyphen);
    if (raw_beg == (uint32_t) -1) {
        /* parseDecimal already printed an overflow error */
        free(buf);
        return (uint32_t) -1;
    }
    if (raw_beg == 0) {
        fprintf(stderr, "[E::parseSingleRange] Range coordinates are 1-based; the minimum start is 1\n");
        free(buf);
        return (uint32_t) -1;
    }
    *beg = raw_beg - 1;

    if (*hyphen == '\0') {
        *end = *beg + 1;
    } else if (*hyphen == '-') {
        *end = parseDecimal(hyphen+1, NULL);
        if (*end == (uint32_t) -1) {
            free(buf);
            return (uint32_t) -1;
        }
    } else {
        fprintf(stderr, "[E::parseSingleRange] Unknown separator: '%c'\n", *hyphen);
        free(buf);
        return (uint32_t) -1;
    }

    if (*beg >= *end) {
        fprintf(stderr, "[E::parseSingleRange] Range start cannot be equal to or greater than end\n");
        free(buf);
        return (uint32_t) -1;
    }
    free(buf);
    return tid;
}

// adjust ----------------------------------------------------------------------

static void help_adjust(void) {
    printf(
        "bwtk v%s  Copyright (C) %s  Benjamin Jean-Marie Tremblay\n"
        "bwtk adjust [options] -i <in.bw> -o <out.bw>\n"
        "    -i    Input bigWig file\n"
        "    -o    Output bigWig file\n"
        "    -B    Output as bedGraph.gz ('-o-' for ungzipped stdout)\n"
        "    -b    Subset to ranges in a BED file ('-' for stdin)\n"
        "    -v    Invert -b: drop the BED ranges instead of keeping them\n"
        "    -r    Subset to a single range (chrName:X-Y)\n"
        "    -w    Average scores in windows of this size (bp), skipping bases without signal\n"
        "    -N    Scale scores so the total signal (sum of score x bp) equals this value\n"
        TRANSFORM_HELP
        "    -h    Print this message and exit\n"
        "Order of operations: N -> w -> a -> m -> l -> t -> T -> s\n"
        , BWTK_VERSION, BWTK_YEAR
    );
}

// State for walking the adjust ranges: either summing signal (-N) or writing it out.
typedef struct {
    output_t *out;
    ranges_t *ranges;
    transform_t *tf;
    bool count_only;
    double total;
    uint32_t window;
    char *wchrom;
    uint32_t wstart, wend;
    double wsum;
    uint64_t wcov;
} adjust_ctx_t;

static void adjust_window_flush(adjust_ctx_t *c) {
    if (!c->wcov) return;
    float val = apply_transform(c->tf, (float) (c->wsum / (double) c->wcov));
    ranges_push(c->out, c->ranges, c->wchrom, c->wstart, c->wend, val);
    c->wsum = 0;
    c->wcov = 0;
}

// Handle [s, e) of one interval inside the range [rs, re).
static void adjust_interval(adjust_ctx_t *c, char *chrom, const uint32_t rs, const uint32_t re,
        uint32_t s, const uint32_t e, const float v) {
    if (c->count_only) {
        if (!isnan(v)) c->total += (double) v * (double) (e - s);
    } else if (!c->window) {
        ranges_push(c->out, c->ranges, chrom, s, e, apply_transform(c->tf, v));
    } else {
        while (s < e) {
            uint32_t grid = s - s % c->window;
            uint32_t ws = max(grid, rs);
            uint32_t we = (uint32_t) min((uint64_t) grid + c->window, (uint64_t) re);
            if (c->wcov && (c->wchrom != chrom || c->wstart != ws)) adjust_window_flush(c);
            if (!c->wcov) {
                c->wchrom = chrom;
                c->wstart = ws;
                c->wend = we;
            }
            uint32_t n = min(e, we) - s;
            c->wsum += (double) v * (double) n;
            c->wcov += n;
            s += n;
        }
    }
}

static int adjust_ranges(bigWigFile_t *bw, bed_t *bed, adjust_ctx_t *c) {
    for (int64_t i = 0; i < bw->cl->nKeys; i++) {
        char *chromName = bw->cl->chrom[i];
        khint_t k = kh_get(bedHash, bed->data, chromName);
        if (k == kh_end(bed->data)) continue;
        bedList_t *b = &kh_val(bed->data, k);
        for (int j = 0; j < b->n; j++) {
            uint32_t bed_start = b->a[j].beg, bed_end = min(b->a[j].end, bw->cl->len[i]);
            if (bed_start >= bed_end) continue;
            bwOverlapIterator_t *bwIt = bwOverlappingIntervalsIterator(bw, chromName, bed_start, bed_end, BW_ITERATOR_CHUNKS);
            if (bwIt == NULL) {
                fprintf(stderr, "[E::adjust] Error traversing bigWig\n");
                return 1;
            }
            while (bwIt->data) {
                for (int64_t h = 0; h < bwIt->intervals->l; h++) {
                    uint32_t start = max(bwIt->intervals->start[h], bed_start);
                    uint32_t end = min(bwIt->intervals->end[h], bed_end);
                    if (start < end) adjust_interval(c, chromName, bed_start, bed_end, start, end, bwIt->intervals->value[h]);
                }
                bwIt = bwIteratorNext(bwIt);
                if (bwIt == NULL) {
                    fprintf(stderr, "[E::adjust] Error traversing bigWig\n");
                    return 1;
                }
            }
            bwIteratorDestroy(bwIt);
            if (!c->count_only) adjust_window_flush(c);
        }
    }
    return 0;
}

static int adjust(int argc, char **argv) {
    if (argc == 1) {
        fprintf(stderr, "[E::adjust] No arguments provided\n");
        help_adjust();
        return EXIT_FAILURE;
    }
    if (bwInit(1<<17) != 0) {
        fprintf(stderr, "[E::adjust] Unable to init curl buffer\n");
        return EXIT_FAILURE;
    }
    char *in_path = NULL, *bedfn = NULL, *outfn = NULL, *rRange = NULL;
    bool bg = false, invert = false;
    uint32_t window = 0;
    double target = 0.0;
    transform_t tf;
    transform_init(&tf);
    int opt;
    while ((opt = getopt(argc, argv, "i:b:r:o:Bvw:N:" TRANSFORM_OPTS "h")) != -1) {
        switch (opt) {
            case 'i': in_path = optarg; break;
            case 'b': bedfn = optarg; break;
            case 'r': rRange = optarg; break;
            case 'o': outfn = optarg; break;
            case 'B': bg = true; break;
            case 'v': invert = true; break;
            case 'w':
                if (!parse_u32(optarg, &window) || window == 0) {
                    fprintf(stderr, "[E::adjust] -w must be a positive integer\n");
                    return EXIT_FAILURE;
                }
                break;
            case 'N':
                if (!parse_double(optarg, &target) || !(target > 0.0) || isinf(target)) {
                    fprintf(stderr, "[E::adjust] -N must be a positive number\n");
                    return EXIT_FAILURE;
                }
                break;
            case 'h':
                help_adjust();
                return EXIT_SUCCESS;
            default:
                if (parse_transform_opt(&tf, opt, optarg, "adjust") != 1) return EXIT_FAILURE;
        }
    }
    if (transform_check(&tf, "adjust")) return EXIT_FAILURE;
    if (outfn == NULL) {
        fprintf(stderr, "[E::adjust] Missing -o\n");
        return EXIT_FAILURE;
    }
    if (in_path == NULL) {
        fprintf(stderr, "[E::adjust] Missing -i\n");
        return EXIT_FAILURE;
    }
    if (bedfn != NULL && rRange != NULL) {
        fprintf(stderr, "[E::adjust] -b and -r cannot both be used\n");
        return EXIT_FAILURE;
    }
    if (invert && bedfn == NULL) {
        fprintf(stderr, "[E::adjust] -v requires -b\n");
        return EXIT_FAILURE;
    }
    bigWigFile_t *bw_in = open_bw_input(in_path, "adjust");
    if (bw_in == NULL) return EXIT_FAILURE;

    bed_t *bed;
    if (bedfn != NULL) {
        bed = readBED(bedfn, false, 0, 0, 0);
        if (bed == NULL) return EXIT_FAILURE;
        bed_index(bed->data);
        bed->n = bed_unify(bed->data);
        if (invert) {
            bed_t *keep = bed_complement(bw_in, bed->data);
            freeBED(bed, true, true);
            bed = keep;
        }
    } else if (rRange != NULL) {
        uint32_t beg, end;
        uint32_t tid = parseSingleRange(rRange, bw_in, &beg, &end);
        if (tid == (uint32_t) -1) return EXIT_FAILURE;
        bed = bed_from_bigwig(bw_in, tid, beg, end);
    } else {
        bed = bed_from_bigwig(bw_in, -1, 0, 0);
    }

    adjust_ctx_t ctx = { 0 };
    ctx.tf = &tf;
    ctx.window = window;
    if (target > 0.0) {
        ctx.count_only = true;
        if (adjust_ranges(bw_in, bed, &ctx)) return EXIT_FAILURE;
        if (!(ctx.total > 0.0) || isinf(ctx.total)) {
            fprintf(stderr, "[E::adjust] Can't use -N: the total signal is %g\n", ctx.total);
            return EXIT_FAILURE;
        }
        tf.use_scale = true;
        tf.scale = (float) (target / ctx.total);
        fprintf(stderr, "[I::adjust] Total signal is %g, scaling by %g\n", ctx.total, (double) tf.scale);
        ctx.count_only = false;
    }

    output_t out;
    if (output_open(&out, "adjust", outfn, bg)) return EXIT_FAILURE;
    if (output_write_header(&out, bw_in->cl->chrom, bw_in->cl->len, bw_in->cl->nKeys)) {
        goto adjust_fail;
    }

    ranges_t *ranges = ranges_new();
    ctx.out = &out;
    ctx.ranges = ranges;
    if (adjust_ranges(bw_in, bed, &ctx)) goto adjust_fail;
    ranges_flush(&out, ranges);
    if (output_close(&out)) return EXIT_FAILURE;
    transform_report(&tf, "adjust");

    ranges_free(ranges);
    freeBED(bed, bedfn != NULL && !invert, bedfn != NULL && !invert);
    bwClose(bw_in);
    bwCleanup();
    return EXIT_SUCCESS;

adjust_fail:
    output_abort(&out);
    return EXIT_FAILURE;
}

// Called for each BED range on a chromosome of the bigWig; returns nonzero on error.
typedef int (*range_fn_t)(bigWigFile_t *bw, int64_t tid, const bedItem_t *item, void *ctx);

// Open an anonymous read/write temporary file in $TMPDIR (or /tmp), or return NULL.
static FILE *open_temp(void) {
    const char *dir = getenv("TMPDIR");
    if (dir == NULL || !*dir) dir = "/tmp";
    char *path = alloc(strlen(dir) + 16);
    sprintf(path, "%s/bwtk.XXXXXX", dir);
    int fd = mkstemp(path);
    if (fd != -1) unlink(path);
    free(path);
    return fd == -1 ? NULL : fdopen(fd, "w+");
}

// Visit BED ranges sorted (for libBigWig's block cache); keep_order writes via a temp file, then copies rows back in input order. Returns the count or -1.
static int64_t bed_visit(bigWigFile_t *bw, bed_t *bed, const bool keep_order, range_fn_t fn, void *ctx, FILE **fout) {
    FILE *out = *fout, *tmp = NULL;
    off_t *row_off = NULL;
    size_t *row_len = NULL, row_cap = 0;
    char *row = NULL;
    int64_t n = 0;
    if (keep_order) {
        tmp = open_temp();
        if (tmp == NULL) {
            fprintf(stderr, "[E::bed_visit] Failed to create a temporary file: %s\n", strerror(errno));
            return -1;
        }
        // Rows are found by namei; ranges on chromosomes missing from the bigWig keep offset -1.
        row_off = alloc(sizeof(off_t) * max(bed->n, 1));
        row_len = alloc(sizeof(size_t) * max(bed->n, 1));
        for (int64_t i = 0; i < bed->n; i++) row_off[i] = -1;
        *fout = tmp;
    }
    for (int64_t i = 0; i < bw->cl->nKeys; i++) {
        khint_t k = kh_get(bedHash, bed->data, bw->cl->chrom[i]);
        if (k == kh_end(bed->data)) continue;
        bedList_t *b = &kh_val(bed->data, k);
        for (int j = 0; j < b->n; j++, n++) {
            off_t before = keep_order ? ftello(tmp) : 0;
            if (fn(bw, i, &b->a[j], ctx)) goto error;
            if (keep_order) {
                row_off[b->a[j].namei] = before;
                row_len[b->a[j].namei] = (size_t) (ftello(tmp) - before);
            }
        }
    }
    if (!keep_order) return n;
    *fout = out;
    if (fflush(tmp) != 0 || ferror(tmp)) goto io_error;
    for (int64_t i = 0; i < bed->n; i++) {
        if (row_off[i] == -1) continue;
        size_t len = row_len[i];
        if (len > row_cap) {
            free(row);
            row_cap = len;
            row = alloc(row_cap);
        }
        if (pread(fileno(tmp), row, len, row_off[i]) != (ssize_t) len) goto io_error;
        if (fwrite(row, 1, len, out) != len) goto io_error;
    }
    free(row);
    free(row_off);
    free(row_len);
    fclose(tmp);
    return n;
io_error:
    fprintf(stderr, "[E::bed_visit] Failed to reorder rows through a temporary file: %s\n", strerror(errno));
error:
    if (keep_order) {
        *fout = out;
        free(row);
        free(row_off);
        free(row_len);
        fclose(tmp);
    }
    return -1;
}

// score ----------------------------------------------------------------------

static void help_score(void) {
    printf(
        "bwtk v%s  Copyright (C) %s  Benjamin Jean-Marie Tremblay\n"
        "bwtk score [options] -i <file.bw> -o <scores.tsv>\n"
        "    -i    Input bigWig\n"
        "    -o    Output scores in TSV format (use '-' for stdout)\n"
        "    -b    BED file to score, otherwise scores chromosomes ('-' for stdin)\n"
        "    -B    Return a BED with this stat as the score (size, covered, sum, mean0, mean, min, max)\n"
        "    -k    Keep the BED order (default: bigWig chromosome order, then position)\n"
        "    -h    Print this message and exit\n"
        , BWTK_VERSION, BWTK_YEAR
    );
}

enum BWSTAT {
    NONE,
    SIZE,
    COVERED,
    SUM,
    MEAN0,
    MEAN,
    MIN,
    MAX,
};

static const char *BWSTAT_NAMES[] = {
    NULL, "size", "covered", "sum", "mean0", "mean", "min", "max"
};

typedef struct {
    FILE *fout;
    bed_t *bed;
    enum BWSTAT stat;
} score_ctx_t;

static int score_range(bigWigFile_t *bw, int64_t tid, const bedItem_t *item, void *vctx) {
    score_ctx_t *c = vctx;
    char *chromName = bw->cl->chrom[tid];
    uint32_t bed_start = item->beg, bed_end = item->end;
    uint32_t size = bed_end - bed_start, covered = 0;
    double sum = 0, mean0 = (double) NAN, mean = (double) NAN, min_val = (double) NAN, max_val = (double) NAN;
    bool first = true;
    bwOverlapIterator_t *bwVals = bwOverlappingIntervalsIterator(bw, chromName, bed_start, bed_end, BW_ITERATOR_CHUNKS);
    if (bwVals == NULL) {
        fprintf(stderr, "[E::score] Error traversing bigWig\n");
        return 1;
    }
    while (bwVals->data) {
        for (int64_t h = 0; h < bwVals->intervals->l; h++) {
            double v = (double) bwVals->intervals->value[h];
            if (first) {
                max_val = min_val = v;
                first = false;
            }
            min_val = min(min_val, v);
            max_val = max(max_val, v);
            uint32_t start = max(bed_start, bwVals->intervals->start[h]);
            uint32_t end = min(bed_end, bwVals->intervals->end[h]);
            covered += end - start;
            sum += v * (double) (end - start);
        }
        bwVals = bwIteratorNext(bwVals);
        if (bwVals == NULL) {
            fprintf(stderr, "[E::score] Error traversing bigWig\n");
            return 1;
        }
    }
    bwIteratorDestroy(bwVals);
    if (covered) {
        mean = sum / (double) covered;
        mean0 = sum / (double) size;
    }
    const char *name = c->bed->names[item->namei];
    if (c->stat == NONE) {
        fprintf(c->fout, "%s\t%u\t%u\t%g\t%g\t%g\t%g\t%g\n", name, size, covered, pnan(sum), pnan(mean0), pnan(mean), pnan(min_val), pnan(max_val));
    } else if (c->stat == SIZE || c->stat == COVERED) {
        fprintf(c->fout, "%s\t%u\t%u\t%s\t%u\t%c\n", chromName, bed_start, bed_end, name,
                c->stat == SIZE ? size : covered, item->strand);
    } else {
        double v = c->stat == SUM ? sum : c->stat == MEAN0 ? mean0 : c->stat == MEAN ? mean
                 : c->stat == MIN ? min_val : max_val;
        fprintf(c->fout, "%s\t%u\t%u\t%s\t%g\t%c\n", chromName, bed_start, bed_end, name, pnan(v), item->strand);
    }
    return 0;
}

static int score(int argc, char **argv) {
    if (argc == 1) {
        fprintf(stderr, "[E::score] No arguments provided\n");
        help_score();
        return EXIT_FAILURE;
    }
    if (bwInit(1<<17) != 0) {
        fprintf(stderr, "[E::score] Unable to init curl buffer\n");
        return EXIT_FAILURE;
    }
    char *in_path = NULL, *bedfn = NULL, *outfn = NULL, *bedStatString = NULL;
    enum BWSTAT bedStat = NONE;
    bool keep_order = false;
    int opt;
    while ((opt = getopt(argc, argv, "i:b:o:B:kh")) != -1) {
        switch (opt) {
            case 'k': keep_order = true; break;
            case 'i': in_path = optarg; break;
            case 'b': bedfn = optarg; break;
            case 'o': outfn = optarg; break;
            case 'B': bedStatString = optarg; break;
            case 'h':
                help_score();
                return EXIT_SUCCESS;
            default:
                return EXIT_FAILURE;
        }
    }
    if (bedStatString != NULL) {
        for (int s = SIZE; s <= MAX; s++) {
            if (strcmp(bedStatString, BWSTAT_NAMES[s]) == 0) bedStat = (enum BWSTAT) s;
        }
        if (bedStat == NONE) {
            fprintf(stderr, "[E::score] Unknown stat '%s': expected one of\n", bedStatString);
            fprintf(stderr, "[E::score]   size, covered, sum, mean0, mean, min, max\n");
            return EXIT_FAILURE;
        }
    }
    if (in_path == NULL) {
        fprintf(stderr, "[E::score] Missing -i\n");
        return EXIT_FAILURE;
    }
    if (outfn == NULL) {
        fprintf(stderr, "[E::score] Missing -o\n");
        return EXIT_FAILURE;
    }
    bigWigFile_t *bw = open_bw_input(in_path, "score");
    if (bw == NULL) return EXIT_FAILURE;
    bed_t *bed;
    if (bedfn != NULL) {
        bed = readBED(bedfn, false, 0, 0, 0);
        if (bed == NULL) return EXIT_FAILURE;
        bed_index(bed->data);
    } else {
        bed = bed_from_bigwig(bw, -1, 0, 0);
    }
    FILE *fout = open_text_output(outfn, "score");
    if (fout == NULL) return EXIT_FAILURE;

    if (bedStat == NONE) {
        fputs("name\tsize\tcovered\tsum\tmean0\tmean\tmin\tmax\n", fout);
    }

    score_ctx_t ctx = { fout, bed, bedStat };
    int64_t nranges = bed_visit(bw, bed, keep_order, score_range, &ctx, &ctx.fout);
    if (nranges < 0) {
        abort_text_output(fout, outfn);
        return EXIT_FAILURE;
    }
    if (!nranges) {
        fprintf(stderr, "[E::score] Found zero valid BED ranges in bigWig\n");
        return EXIT_FAILURE;
    }
    if (nranges < bed->n) {
        fprintf(stderr, "[W::score] Found only %"PRId64"/%"PRId64" ranges in bigWig (missing chroms)\n", nranges, bed->n);
    }

    if (fclose(fout) != 0) {
        fprintf(stderr, "[E::score] Failed to close output stream: %s\n", strerror(errno));
        return EXIT_FAILURE;
    }
    freeBED(bed, bedfn != NULL, bedfn != NULL);
    bwClose(bw);
    bwCleanup();
    return EXIT_SUCCESS;
}

// values ----------------------------------------------------------------------

static void help_values(void) {
    printf(
        "bwtk v%s  Copyright (C) %s  Benjamin Jean-Marie Tremblay\n"
        "bwtk values [options] -i <file.bw> -b <ranges.bed> -o <values.tsv>\n"
        "    -i    Input bigWig\n"
        "    -b    BED file with ranges to extract values from ('-' for stdin)\n"
        "    -o    Output values in TSV format (use '-' for stdout)\n"
        "    -s    Desired size of ranges, will be resized from the centre\n"
        "    -l    Resize ranges from the left with -s (based on strand)\n"
        "    -r    Resize ranges from the right with -s (based on strand)\n"
        "    -n    Report the means of this many bins per range (ranges can then differ in size)\n"
        "    -a    Collapse all ranges into one row: mean, median or sum\n"
        "    -e    Value for positions without signal [0]\n"
        "    -x    Value for positions off the chromosome [nan]\n"
        "    -k    Keep the BED order (default: bigWig chromosome order, then position)\n"
        "    -h    Print this message and exit\n"
        "Bins and -a skip nan values (use '-e nan' to skip positions without signal).\n"
        , BWTK_VERSION, BWTK_YEAR
    );
}

enum VALUES_AGG { AGG_NONE, AGG_MEAN, AGG_MEDIAN, AGG_SUM };

typedef struct {
    FILE *fout;
    bed_t *bed;
    uint32_t nbins, width;
    float empty_val, off_val;
    enum VALUES_AGG agg;
    float *row, *out;
    uint32_t row_cap;
    char *line;
    double *acc_sum;
    uint64_t *acc_n;
    float *store;
    size_t store_n, store_cap;
} values_ctx_t;

// Longest "\t%g" of a float, e.g. "\t-1.17549e-38", plus the NUL.
#define VALUE_CELL_MAX 16

// Write one row of n values after its name.
static void values_write_row(values_ctx_t *c, const char *name, const float *vals, const uint32_t n) {
    // Values repeat across bases, so only format a cell when its bits change.
    char cell[VALUE_CELL_MAX], *w = c->line;
    int cell_len = 0;
    uint32_t last_bits = 0;
    for (uint32_t h = 0; h < n; h++) {
        uint32_t bits;
        memcpy(&bits, &vals[h], sizeof bits);
        if (!h || bits != last_bits) {
            if (isnan(vals[h])) {
                memcpy(cell, "\tnan", 5);
                cell_len = 4;
            } else {
                cell_len = snprintf(cell, sizeof cell, "\t%g", (double) vals[h]);
            }
            last_bits = bits;
        }
        memcpy(w, cell, cell_len);
        w += cell_len;
    }
    *w++ = '\n';
    fputs(name, c->fout);
    fwrite(c->line, 1, w - c->line, c->fout);
}

static int values_range(bigWigFile_t *bw, int64_t tid, const bedItem_t *item, void *vctx) {
    values_ctx_t *c = vctx;
    char *chromName = bw->cl->chrom[tid];
    uint32_t chromLen = bw->cl->len[tid], beg = item->beg, end = item->end;
    // With -s every range has the same size, and ranges clipped at 0 by readBED() are missing bases off the left end.
    uint32_t size = c->bed->size ? c->bed->size : end - beg, lpad = size - (end - beg);
    if (size > c->row_cap) {
        free(c->row);
        c->row_cap = size;
        c->row = alloc(sizeof(float) * c->row_cap);
    }
    float *row = c->row;
    for (uint32_t h = 0; h < size; h++) row[h] = c->off_val;
    uint32_t on_chrom_end = min(end, chromLen);
    if (beg < on_chrom_end) {
        bwOverlappingIntervals_t *bwVals = bwGetValues(bw, chromName, beg, on_chrom_end, 1);
        if (bwVals == NULL) {
            fprintf(stderr, "[E::values] Failed to extract ranges from bigWig: %s:%u-%u\n", chromName, beg, end);
            return 1;
        }
        for (uint32_t h = 0; h < bwVals->l; h++) {
            row[lpad + h] = isnan(bwVals->value[h]) ? c->empty_val : bwVals->value[h];
        }
        bwDestroyOverlappingIntervals(bwVals);
    }
    if (item->strand == '-') {
        for (uint32_t lo = 0, hi = size; lo + 1 < hi; lo++, hi--) {
            float tmp = row[lo];
            row[lo] = row[hi - 1];
            row[hi - 1] = tmp;
        }
    }
    const float *vals = row;
    if (c->nbins) {
        // Bin i covers bases [i * size / nbins, (i + 1) * size / nbins), so bins differ by at most one base.
        for (uint32_t i = 0; i < c->nbins; i++) {
            uint32_t b0 = (uint32_t) ((uint64_t) i * size / c->nbins), b1 = (uint32_t) ((uint64_t) (i + 1) * size / c->nbins);
            double sum = 0;
            uint32_t n = 0;
            for (uint32_t h = b0; h < b1; h++) {
                if (!isnan(row[h])) sum += row[h], n++;
            }
            c->out[i] = n ? (float) (sum / n) : NAN;
        }
        vals = c->out;
    }
    if (c->agg == AGG_NONE) {
        values_write_row(c, c->bed->names[item->namei], vals, c->width);
    } else if (c->agg == AGG_MEDIAN) {
        if (c->store_n + c->width > c->store_cap) {
            c->store_cap = max(c->store_cap * 2, c->store_n + c->width);
            float *tmp = realloc(c->store, sizeof(float) * c->store_cap);
            if (tmp == NULL) {
                fprintf(stderr, "[E::values] Out of memory keeping rows for -a median\n");
                return 1;
            }
            c->store = tmp;
        }
        memcpy(c->store + c->store_n, vals, sizeof(float) * c->width);
        c->store_n += c->width;
    } else {
        for (uint32_t h = 0; h < c->width; h++) {
            if (!isnan(vals[h])) c->acc_sum[h] += vals[h], c->acc_n[h]++;
        }
    }
    return 0;
}

static int cmp_float(const void *a, const void *b) {
    float x = *(const float *) a, y = *(const float *) b;
    return (x > y) - (x < y);
}

// Write the -a row; columns where every range was nan are nan.
static void values_write_agg(values_ctx_t *c) {
    const uint64_t nrows = c->agg == AGG_MEDIAN ? c->store_n / max(c->width, 1) : 0;
    float *col = c->agg == AGG_MEDIAN ? alloc(sizeof(float) * max(nrows, 1)) : NULL;
    for (uint32_t h = 0; h < c->width; h++) {
        if (c->agg == AGG_MEDIAN) {
            uint64_t n = 0;
            for (uint64_t r = 0; r < nrows; r++) {
                float v = c->store[r * c->width + h];
                if (!isnan(v)) col[n++] = v;
            }
            qsort(col, n, sizeof(float), cmp_float);
            c->out[h] = !n ? NAN : n % 2 ? col[n / 2] : (float) (((double) col[n / 2 - 1] + col[n / 2]) / 2);
        } else if (!c->acc_n[h]) {
            c->out[h] = NAN;
        } else {
            c->out[h] = (float) (c->agg == AGG_SUM ? c->acc_sum[h] : c->acc_sum[h] / (double) c->acc_n[h]);
        }
    }
    free(col);
    values_write_row(c, c->agg == AGG_MEAN ? "mean" : c->agg == AGG_MEDIAN ? "median" : "sum", c->out, c->width);
}

static int values(int argc, char **argv) {
    if (argc == 1) {
        fprintf(stderr, "[E::values] No arguments provided\n");
        help_values();
        return EXIT_FAILURE;
    }
    if (bwInit(1<<17) != 0) {
        fprintf(stderr, "[E::values] Unable to init curl buffer\n");
        return EXIT_FAILURE;
    }
    char *in_path = NULL, *bedfn = NULL, *outfn = NULL;
    int size = 0;
    uint32_t nbins = 0;
    float empty_val = 0.0f, off_val = NAN;
    enum VALUES_AGG agg = AGG_NONE;
    bool left = false, right = false, keep_order = false;
    int opt;
    while ((opt = getopt(argc, argv, "i:b:o:s:lrn:a:e:x:kh")) != -1) {
        switch (opt) {
            case 'k': keep_order = true; break;
            case 'i': in_path = optarg; break;
            case 'b': bedfn = optarg; break;
            case 'o': outfn = optarg; break;
            case 's': {
                double tmp;
                if (!parse_double(optarg, &tmp) || tmp <= 0.0 || tmp > INT32_MAX || tmp != (int) tmp) {
                    fprintf(stderr, "[E::values] -s must be a positive integer\n");
                    return EXIT_FAILURE;
                }
                size = (int) tmp;
                break;
            }
            case 'n':
                if (!parse_u32(optarg, &nbins) || nbins == 0 || nbins > INT32_MAX) {
                    fprintf(stderr, "[E::values] -n must be a positive integer\n");
                    return EXIT_FAILURE;
                }
                break;
            case 'a':
                agg = strcmp(optarg, "mean") == 0 ? AGG_MEAN : strcmp(optarg, "median") == 0 ? AGG_MEDIAN
                    : strcmp(optarg, "sum") == 0 ? AGG_SUM : AGG_NONE;
                if (agg == AGG_NONE) {
                    fprintf(stderr, "[E::values] -a must be one of mean, median or sum\n");
                    return EXIT_FAILURE;
                }
                break;
            case 'e': case 'x':
                if (!parse_float(optarg, opt == 'e' ? &empty_val : &off_val)) {
                    fprintf(stderr, "[E::values] Unable to parse '-%c': %s\n", opt, optarg);
                    return EXIT_FAILURE;
                }
                break;
            case 'l': left = true; break;
            case 'r': right = true; break;
            case 'h':
                help_values();
                return EXIT_SUCCESS;
            default:
                return EXIT_FAILURE;
        }
    }
    if (left && right) {
        fprintf(stderr, "[E::values] Use only one of -l and -r\n");
        return EXIT_FAILURE;
    }
    if (bedfn == NULL) {
        fprintf(stderr, "[E::values] Missing -b\n");
        return EXIT_FAILURE;
    }
    if (in_path == NULL) {
        fprintf(stderr, "[E::values] Missing -i\n");
        return EXIT_FAILURE;
    }
    if (outfn == NULL) {
        fprintf(stderr, "[E::values] Missing -o\n");
        return EXIT_FAILURE;
    }
    bigWigFile_t *bw = open_bw_input(in_path, "values");
    if (bw == NULL) return EXIT_FAILURE;
    // Without bins every range must have the same size, so each column is one position.
    bed_t *bed = readBED(bedfn, !nbins, (uint32_t) size, left, right);
    if (bed == NULL) return EXIT_FAILURE;
    bed_index(bed->data);
    FILE *fout = open_text_output(outfn, "values");
    if (fout == NULL) return EXIT_FAILURE;

    values_ctx_t ctx = { 0 };
    ctx.fout = fout;
    ctx.bed = bed;
    ctx.nbins = nbins;
    ctx.width = nbins ? nbins : bed->size;
    ctx.empty_val = empty_val;
    ctx.off_val = off_val;
    ctx.agg = agg;
    ctx.out = alloc(sizeof(float) * max(ctx.width, 1));
    ctx.line = alloc((size_t) ctx.width * (VALUE_CELL_MAX - 1) + 2);
    if (agg == AGG_MEAN || agg == AGG_SUM) {
        ctx.acc_sum = alloc(sizeof(double) * max(ctx.width, 1));
        ctx.acc_n = alloc(sizeof(uint64_t) * max(ctx.width, 1));
    }

    fputs("Range", fout);
    for (uint32_t i = 0; i < ctx.width; i++) {
        fprintf(fout, "\t%u", i + 1);
    }
    fputc('\n', fout);

    // With -a there is only one row, so the order doesn't matter.
    int64_t nranges = bed_visit(bw, bed, keep_order && agg == AGG_NONE, values_range, &ctx, &ctx.fout);
    if (nranges < 0) {
        abort_text_output(fout, outfn);
        return EXIT_FAILURE;
    }
    if (!nranges) {
        fprintf(stderr, "[E::values] Found zero valid BED ranges in bigWig\n");
        abort_text_output(fout, outfn);
        return EXIT_FAILURE;
    }
    if (agg != AGG_NONE) values_write_agg(&ctx);
    free(ctx.row);
    free(ctx.out);
    free(ctx.line);
    free(ctx.acc_sum);
    free(ctx.acc_n);
    free(ctx.store);
    if (nranges < bed->n) {
        fprintf(stderr, "[W::values] Found only %"PRId64"/%"PRId64" ranges in bigWig (missing chroms)\n", nranges, bed->n);
    }

    if (fclose(fout) != 0) {
        fprintf(stderr, "[E::values] Failed to close output stream: %s\n", strerror(errno));
        return EXIT_FAILURE;
    }
    freeBED(bed, true, true);
    bwClose(bw);
    bwCleanup();
    return EXIT_SUCCESS;
}

// chromsizes ------------------------------------------------------------------

static void help_chromsizes(void) {
    printf(
        "bwtk v%s  Copyright (C) %s  Benjamin Jean-Marie Tremblay\n"
        "bwtk chroms [options] -i <file.bw> -o <chrom.sizes>\n"
        "    -i    Input bigWig\n"
        "    -o    Output chrom.sizes file (use '-' for stdout)\n"
        "    -s    Sort by 'name' (like sort -k1,1) or 'size' (largest first) [bigWig order]\n"
        "    -h    Print this message and exit\n"
        , BWTK_VERSION, BWTK_YEAR
    );
}

static const chromList_t *SORT_CL;
static int cmp_chrom_name(const void *a, const void *b) {
    return strcmp(SORT_CL->chrom[*(const int64_t *) a], SORT_CL->chrom[*(const int64_t *) b]);
}
static int cmp_chrom_size(const void *a, const void *b) {
    uint32_t x = SORT_CL->len[*(const int64_t *) a], y = SORT_CL->len[*(const int64_t *) b];
    if (x != y) return x < y ? 1 : -1;
    return cmp_chrom_name(a, b);
}

static int chromsizes(int argc, char **argv) {
    if (argc == 1) {
        fprintf(stderr, "[E::chroms] No arguments provided\n");
        help_chromsizes();
        return EXIT_FAILURE;
    }
    if (bwInit(1<<17) != 0) {
        fprintf(stderr, "[E::chroms] Unable to init curl buffer\n");
        return EXIT_FAILURE;
    }
    int opt;
    char *in_path = NULL, *outfn = NULL, *sort_by = NULL;
    while ((opt = getopt(argc, argv, "i:o:s:h")) != -1) {
        switch (opt) {
            case 'i': in_path = optarg; break;
            case 'o': outfn = optarg; break;
            case 's': sort_by = optarg; break;
            case 'h':
                help_chromsizes();
                return EXIT_SUCCESS;
            default:
                return EXIT_FAILURE;
        }
    }
    if (in_path == NULL) {
        fprintf(stderr, "[E::chroms] Missing -i\n");
        return EXIT_FAILURE;
    }
    if (outfn == NULL) {
        fprintf(stderr, "[E::chroms] Missing -o\n");
        return EXIT_FAILURE;
    }
    if (sort_by != NULL && strcmp(sort_by, "name") != 0 && strcmp(sort_by, "size") != 0) {
        fprintf(stderr, "[E::chroms] -s must be 'name' or 'size'\n");
        return EXIT_FAILURE;
    }
    bigWigFile_t *bw = open_bw_input(in_path, "chroms");
    if (bw == NULL) return EXIT_FAILURE;
    FILE *fout = open_text_output(outfn, "chroms");
    if (fout == NULL) return EXIT_FAILURE;
    int64_t *order = alloc(sizeof(int64_t) * bw->cl->nKeys);
    for (int64_t i = 0; i < bw->cl->nKeys; i++) order[i] = i;
    if (sort_by != NULL) {
        SORT_CL = bw->cl;
        qsort(order, bw->cl->nKeys, sizeof(int64_t), sort_by[1] == 'a' ? cmp_chrom_name : cmp_chrom_size);
    }
    for (int64_t i = 0; i < bw->cl->nKeys; i++) {
        fprintf(fout, "%s\t%"PRIu32"\n", bw->cl->chrom[order[i]], bw->cl->len[order[i]]);
    }
    free(order);
    bwClose(bw);
    bwCleanup();
    if (fclose(fout) != 0) {
        fprintf(stderr, "[E::chroms] Failed to close output stream: %s\n", strerror(errno));
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}

// merge -----------------------------------------------------------------------

static void help_merge(void) {
    printf(
        "bwtk v%s  Copyright (C) %s  Benjamin Jean-Marie Tremblay\n"
        "bwtk merge [options] -o <out.bw> <file1.bw> <file2.bw> [...]\n"
        "    -o    Output bigWig\n"
        "    -B    Output as bedGraph.gz ('-o-' for ungzipped stdout)\n"
        "    -S    Sum values instead of averaging\n"
        "    -M    Take the max value instead of averaging\n"
        "    -n    Take the min value instead of averaging\n"
        "    -z    Treat positions absent from an input as 0 (default: skip them)\n"
        TRANSFORM_HELP
        "    -h    Print this message and exit\n"
        "Order of operations: avg|sum|max|min -> a -> m -> l -> t -> T -> s\n"
        , BWTK_VERSION, BWTK_YEAR
    );
}

// Walks one input's intervals on a chromosome, in order.
typedef struct {
    bwOverlapIterator_t *it;
    uint32_t i;
    bool done;
} merge_cursor_t;

#define CUR_START(c) ((c)->it->intervals->start[(c)->i])
#define CUR_END(c) ((c)->it->intervals->end[(c)->i])
#define CUR_VAL(c) ((c)->it->intervals->value[(c)->i])

// Move past empty batches until the cursor points at an interval or is done. Returns nonzero on error.
static int cursor_fill(merge_cursor_t *c) {
    while (!c->done && c->i >= c->it->intervals->l) {
        c->it = bwIteratorNext(c->it);
        if (c->it == NULL) return 1;
        c->i = 0;
        if (!c->it->data) c->done = true;
    }
    return 0;
}

static int cursor_open(merge_cursor_t *c, bigWigFile_t *bw, char *chrom, const uint32_t len) {
    c->it = bwOverlappingIntervalsIterator(bw, chrom, 0, len, BW_ITERATOR_CHUNKS);
    if (c->it == NULL) return 1;
    c->i = 0;
    c->done = !c->it->data;
    return cursor_fill(c);
}

// Move the cursors to pos, noting which inputs cover it (has, val) and where the segment ends (*next); returns how many cover it or -1.
static int sweep_step(merge_cursor_t *cur, const int n, const uint32_t pos, const uint32_t len, uint32_t *next, bool *has, float *val) {
    int k = 0;
    *next = len;
    for (int j = 0; j < n; j++) {
        merge_cursor_t *c = &cur[j];
        has[j] = false;
        while (!c->done && CUR_END(c) <= pos) {
            c->i++;
            if (cursor_fill(c)) return -1;
        }
        if (c->done) continue;
        if (CUR_START(c) > pos) {
            *next = min(*next, CUR_START(c));
            continue;
        }
        *next = min(*next, CUR_END(c));
        has[j] = true;
        val[j] = CUR_VAL(c);
        k++;
    }
    return k;
}

// Chromosomes present in every input, in the first input's order (shortest length wins).
static chromSizes_t *consensusChroms(bigWigFile_t **bw_in, const int n_bw) {
    khash_t(str_m) *conChroms = kh_init(str_m);
    khint_t k;
    int absent;
    bool warn_about_size_diffs = false;
    for (int i = 0; i < n_bw; i++) {
        for (int64_t j = 0; j < bw_in[i]->cl->nKeys; j++) {
            k = kh_get(str_m, conChroms, bw_in[i]->cl->chrom[j]);
            if (k == kh_end(conChroms)) {
                k = kh_put(str_m, conChroms, bw_in[i]->cl->chrom[j], &absent);
                if (absent == -1) {
                    fprintf(stderr, "[E::consensusChroms] Failed to create conChroms hash table\n");
                    return NULL;
                }
                kh_val(conChroms, k).x = 0;
                kh_val(conChroms, k).y = (int64_t) bw_in[i]->cl->len[j];
            } else if (kh_val(conChroms, k).y != (int64_t) bw_in[i]->cl->len[j]) {
                warn_about_size_diffs = true;
                kh_val(conChroms, k).y = min(kh_val(conChroms, k).y, (int64_t) bw_in[i]->cl->len[j]);
            }
            kh_val(conChroms, k).x++;
        }
    }
    if (warn_about_size_diffs) {
        fprintf(stderr, "[W::consensusChroms] Found identical chromosomes across files with differing lengths\n");
    }
    chromSizes_t *cs = alloc(sizeof(chromSizes_t));
    for (int64_t j = 0; j < bw_in[0]->cl->nKeys; j++) {
        k = kh_get(str_m, conChroms, bw_in[0]->cl->chrom[j]);
        if (kh_val(conChroms, k).x == (int64_t) n_bw) {
            addChromSize(cs, kh_key(conChroms, k), (uint32_t) kh_val(conChroms, k).y);
        }
    }
    int total_chroms = kh_size(conChroms);
    kh_destroy(str_m, conChroms);
    if (!cs->n) {
        fprintf(stderr, "[E::consensusChroms] Found %d possible chromosomes, but none are present in all bigWigs\n", total_chroms);
        freeChromSizes(cs);
        return NULL;
    }
    if (cs->n < total_chroms) {
        fprintf(stderr, "[W::consensusChroms] Found %d possible chromosomes, but only %d are present in all bigWigs\n", total_chroms, cs->n);
    }
    return cs;
}

static int merge(int argc, char **argv) {
    if (argc == 1) {
        fprintf(stderr, "[E::merge] No arguments provided\n");
        help_merge();
        return EXIT_FAILURE;
    }
    if (bwInit(1<<17) != 0) {
        fprintf(stderr, "[E::merge] Unable to init curl buffer\n");
        return EXIT_FAILURE;
    }
    char *outfn = NULL;
    int opt, n_bw;
    transform_t tf;
    transform_init(&tf);
    bool bg = false, sum_only = false, take_max = false, take_min = false, zero_pad = false;
    while ((opt = getopt(argc, argv, "o:BSMnz" TRANSFORM_OPTS "h")) != -1) {
        switch (opt) {
            case 'o': outfn = optarg; break;
            case 'B': bg = true; break;
            case 'S': sum_only = true; break;
            case 'M': take_max = true; break;
            case 'n': take_min = true; break;
            case 'z': zero_pad = true; break;
            case 'h':
                help_merge();
                return EXIT_SUCCESS;
            default:
                if (parse_transform_opt(&tf, opt, optarg, "merge") != 1) return EXIT_FAILURE;
        }
    }
    if (transform_check(&tf, "merge")) return EXIT_FAILURE;
    if ((sum_only + take_max + take_min) > 1) {
        fprintf(stderr, "[E::merge] Use only one of -S, -M and -n\n");
        return EXIT_FAILURE;
    }
    if (outfn == NULL) {
        fprintf(stderr, "[E::merge] Missing -o\n");
        return EXIT_FAILURE;
    }
    if (optind == argc) {
        fprintf(stderr, "[E::merge] Missing input bigWigs\n");
        return EXIT_FAILURE;
    }
    n_bw = argc - optind;
    if (n_bw < 2) {
        fprintf(stderr, "[E::merge] Expected at least two input bigWigs\n");
        return EXIT_FAILURE;
    }
    bigWigFile_t **bw_in = alloc(sizeof(*bw_in) * n_bw);
    for (int i = 0; i < n_bw; i++) {
        bw_in[i] = open_bw_input(argv[optind + i], "merge");
        if (!bw_in[i]) return EXIT_FAILURE;
    }
    chromSizes_t *cs = consensusChroms(bw_in, n_bw);
    if (cs == NULL) return EXIT_FAILURE;

    output_t out;
    if (output_open(&out, "merge", outfn, bg)) return EXIT_FAILURE;
    if (output_write_header(&out, cs->chroms, cs->sizes, cs->n)) goto merge_fail;

    // Sweep each chromosome from one interval boundary to the next, so each segment is aggregated once.
    ranges_t *ranges = ranges_new();
    merge_cursor_t *cur = alloc(sizeof(merge_cursor_t) * n_bw);
    bool *has = alloc(sizeof(bool) * n_bw);
    float *vals = alloc(sizeof(float) * n_bw);
    for (int i = 0; i < cs->n; i++) {
        const uint32_t len = cs->sizes[i];
        for (int j = 0; j < n_bw; j++) {
            if (cursor_open(&cur[j], bw_in[j], cs->chroms[i], len)) {
                fprintf(stderr, "[E::merge] Error traversing bigWig\n");
                goto merge_fail;
            }
        }
        uint32_t pos = 0;
        while (pos < len) {
            uint32_t next;
            const int n_has = sweep_step(cur, n_bw, pos, len, &next, has, vals);
            if (n_has < 0) {
                fprintf(stderr, "[E::merge] Error traversing bigWig\n");
                goto merge_fail;
            }
            int k = 0;
            float acc = 0.0f;
            for (int j = 0; j < n_bw; j++) {
                if (!has[j]) continue;
                const float v = vals[j];
                if (take_max) acc = k ? max(acc, v) : v;
                else if (take_min) acc = k ? min(acc, v) : v;
                else acc += v;
                k++;
            }
            if (k || zero_pad) {
                if (!take_max && !take_min && !sum_only) acc /= zero_pad ? (float) n_bw : (float) k;
                // zero_pad with min/max: inputs without data contribute 0
                if (zero_pad && k < n_bw) {
                    if (take_min) acc = min(acc, 0.0f);
                    else if (take_max) acc = max(acc, 0.0f);
                }
                ranges_push(&out, ranges, cs->chroms[i], pos, next, apply_transform(&tf, acc));
            }
            pos = next;
        }
        for (int j = 0; j < n_bw; j++) bwIteratorDestroy(cur[j].it);
    }
    ranges_flush(&out, ranges);
    free(cur);
    free(has);
    free(vals);

    if (output_close(&out)) return EXIT_FAILURE;
    transform_report(&tf, "merge");
    ranges_free(ranges);
    freeChromSizes(cs);
    for (int i = 0; i < n_bw; i++) {
        bwClose(bw_in[i]);
    }
    free(bw_in);
    bwCleanup();
    return EXIT_SUCCESS;

merge_fail:
    output_abort(&out);
    return EXIT_FAILURE;
}

// compare ---------------------------------------------------------------------

static void help_compare(void) {
    printf(
        "bwtk v%s  Copyright (C) %s  Benjamin Jean-Marie Tremblay\n"
        "bwtk compare [options] -o <out.bw> <a.bw> <b.bw>\n"
        "    -o    Output bigWig\n"
        "    -B    Output as bedGraph.gz ('-o-' for ungzipped stdout)\n"
        "    -d    Take the difference (a - b) instead of the log2 ratio\n"
        "    -r    Take the ratio (a / b) instead of the log2 ratio\n"
        "    -p    Pseudocount added to a and b for -r and the log2 ratio [1]\n"
        "    -z    Treat positions absent from one input as 0 (default: skip them)\n"
        TRANSFORM_HELP
        "    -h    Print this message and exit\n"
        "Positions absent from both inputs are always skipped.\n"
        "Order of operations: log2|ratio|diff -> a -> m -> l -> t -> T -> s\n"
        , BWTK_VERSION, BWTK_YEAR
    );
}

static int compare(int argc, char **argv) {
    if (argc == 1) {
        fprintf(stderr, "[E::compare] No arguments provided\n");
        help_compare();
        return EXIT_FAILURE;
    }
    if (bwInit(1<<17) != 0) {
        fprintf(stderr, "[E::compare] Unable to init curl buffer\n");
        return EXIT_FAILURE;
    }
    char *outfn = NULL;
    int opt;
    double pseudo = 1.0;
    transform_t tf;
    transform_init(&tf);
    bool bg = false, diff = false, ratio = false, zero_pad = false;
    while ((opt = getopt(argc, argv, "o:Bdrp:z" TRANSFORM_OPTS "h")) != -1) {
        switch (opt) {
            case 'o': outfn = optarg; break;
            case 'B': bg = true; break;
            case 'd': diff = true; break;
            case 'r': ratio = true; break;
            case 'z': zero_pad = true; break;
            case 'p':
                if (!parse_double(optarg, &pseudo) || pseudo < 0.0 || isinf(pseudo)) {
                    fprintf(stderr, "[E::compare] -p must be a number >= 0\n");
                    return EXIT_FAILURE;
                }
                break;
            case 'h':
                help_compare();
                return EXIT_SUCCESS;
            default:
                if (parse_transform_opt(&tf, opt, optarg, "compare") != 1) return EXIT_FAILURE;
        }
    }
    if (transform_check(&tf, "compare")) return EXIT_FAILURE;
    if (diff && ratio) {
        fprintf(stderr, "[E::compare] Use only one of -d and -r\n");
        return EXIT_FAILURE;
    }
    if (outfn == NULL) {
        fprintf(stderr, "[E::compare] Missing -o\n");
        return EXIT_FAILURE;
    }
    if (argc - optind != 2) {
        fprintf(stderr, "[E::compare] Expected two input bigWigs\n");
        return EXIT_FAILURE;
    }
    bigWigFile_t *bw_in[2];
    for (int i = 0; i < 2; i++) {
        bw_in[i] = open_bw_input(argv[optind + i], "compare");
        if (!bw_in[i]) return EXIT_FAILURE;
    }
    chromSizes_t *cs = consensusChroms(bw_in, 2);
    if (cs == NULL) return EXIT_FAILURE;

    output_t out;
    if (output_open(&out, "compare", outfn, bg)) return EXIT_FAILURE;
    if (output_write_header(&out, cs->chroms, cs->sizes, cs->n)) goto compare_fail;

    ranges_t *ranges = ranges_new();
    merge_cursor_t cur[2];
    bool has[2];
    float vals[2];
    int64_t n_skipped = 0;
    for (int i = 0; i < cs->n; i++) {
        const uint32_t len = cs->sizes[i];
        for (int j = 0; j < 2; j++) {
            if (cursor_open(&cur[j], bw_in[j], cs->chroms[i], len)) {
                fprintf(stderr, "[E::compare] Error traversing bigWig\n");
                goto compare_fail;
            }
        }
        uint32_t pos = 0;
        while (pos < len) {
            uint32_t next;
            const int k = sweep_step(cur, 2, pos, len, &next, has, vals);
            if (k < 0) {
                fprintf(stderr, "[E::compare] Error traversing bigWig\n");
                goto compare_fail;
            }
            if (k == 2 || (k == 1 && zero_pad)) {
                const double a = has[0] ? vals[0] : 0.0, b = has[1] ? vals[1] : 0.0;
                double v = diff ? a - b : (a + pseudo) / (b + pseudo);
                if (!diff && !ratio) v = log2(v);
                // Dividing by 0 or a log2 of a negative ratio isn't written, since nan/inf would also spoil the header stats.
                if (isfinite(v)) {
                    ranges_push(&out, ranges, cs->chroms[i], pos, next, apply_transform(&tf, (float) v));
                } else {
                    n_skipped++;
                }
            }
            pos = next;
        }
        for (int j = 0; j < 2; j++) bwIteratorDestroy(cur[j].it);
    }
    ranges_flush(&out, ranges);

    if (output_close(&out)) return EXIT_FAILURE;
    if (n_skipped) {
        fprintf(stderr, "[W::compare] Skipped %"PRId64" interval(s) without a finite result (division by 0 or log2 of a ratio <= 0, see -p)\n", n_skipped);
    }
    transform_report(&tf, "compare");
    ranges_free(ranges);
    freeChromSizes(cs);
    for (int i = 0; i < 2; i++) bwClose(bw_in[i]);
    bwCleanup();
    return EXIT_SUCCESS;

compare_fail:
    output_abort(&out);
    return EXIT_FAILURE;
}

// regions ---------------------------------------------------------------------

static void help_regions(void) {
    printf(
        "bwtk v%s  Copyright (C) %s  Benjamin Jean-Marie Tremblay\n"
        "bwtk regions [options] -c <cutoff> -i <file.bw> -o <regions.bed>\n"
        "    -i    Input bigWig\n"
        "    -o    Output BED file (use '-' for stdout)\n"
        "    -c    Keep bases with a score of at least this value\n"
        "    -v    Keep bases with a score below the cutoff instead\n"
        "    -g    Join regions separated by at most this many bp [0]\n"
        "    -m    Minimum region size (bp), after joining [1]\n"
        "    -h    Print this message and exit\n"
        "Bases without signal are never kept. The BED score is the region's max (min with -v).\n"
        , BWTK_VERSION, BWTK_YEAR
    );
}

typedef struct {
    FILE *fout;
    const char *chrom;
    bool open, invert;
    uint32_t start, end, gap, min_size;
    float best;
    int64_t n;
} regions_ctx_t;

static void regions_emit(regions_ctx_t *c) {
    if (c->open && c->end - c->start >= c->min_size) {
        fprintf(c->fout, "%s\t%"PRIu32"\t%"PRIu32"\t%s:%"PRIu32"-%"PRIu32"\t%g\t.\n", c->chrom, c->start, c->end,
                c->chrom, c->start, c->end, pnan(c->best));
        c->n++;
    }
    c->open = false;
}

static int regions(int argc, char **argv) {
    if (argc == 1) {
        fprintf(stderr, "[E::regions] No arguments provided\n");
        help_regions();
        return EXIT_FAILURE;
    }
    if (bwInit(1<<17) != 0) {
        fprintf(stderr, "[E::regions] Unable to init curl buffer\n");
        return EXIT_FAILURE;
    }
    char *in_path = NULL, *outfn = NULL;
    double cutoff = 0.0;
    bool has_cutoff = false;
    regions_ctx_t ctx = { 0 };
    ctx.min_size = 1;
    int opt;
    while ((opt = getopt(argc, argv, "i:o:c:vg:m:h")) != -1) {
        switch (opt) {
            case 'i': in_path = optarg; break;
            case 'o': outfn = optarg; break;
            case 'v': ctx.invert = true; break;
            case 'c':
                if (!parse_double(optarg, &cutoff) || isnan(cutoff)) {
                    fprintf(stderr, "[E::regions] Unable to parse '-c': %s\n", optarg);
                    return EXIT_FAILURE;
                }
                has_cutoff = true;
                break;
            case 'g': case 'm':
                if (!parse_u32(optarg, opt == 'g' ? &ctx.gap : &ctx.min_size)) {
                    fprintf(stderr, "[E::regions] -%c must be a non-negative integer\n", opt);
                    return EXIT_FAILURE;
                }
                break;
            case 'h':
                help_regions();
                return EXIT_SUCCESS;
            default:
                return EXIT_FAILURE;
        }
    }
    if (!has_cutoff) {
        fprintf(stderr, "[E::regions] Missing -c\n");
        return EXIT_FAILURE;
    }
    if (in_path == NULL) {
        fprintf(stderr, "[E::regions] Missing -i\n");
        return EXIT_FAILURE;
    }
    if (outfn == NULL) {
        fprintf(stderr, "[E::regions] Missing -o\n");
        return EXIT_FAILURE;
    }
    bigWigFile_t *bw = open_bw_input(in_path, "regions");
    if (bw == NULL) return EXIT_FAILURE;
    FILE *fout = open_text_output(outfn, "regions");
    if (fout == NULL) return EXIT_FAILURE;
    ctx.fout = fout;
    // Scores are floats, so compare against the float cutoff (e.g. 0.7f is below the double 0.7).
    const float cut = (float) cutoff;
    for (int64_t i = 0; i < bw->cl->nKeys; i++) {
        ctx.chrom = bw->cl->chrom[i];
        bwOverlapIterator_t *it = bwOverlappingIntervalsIterator(bw, ctx.chrom, 0, bw->cl->len[i], BW_ITERATOR_CHUNKS);
        if (it == NULL) goto regions_fail;
        while (it->data) {
            for (uint32_t h = 0; h < it->intervals->l; h++) {
                const float v = it->intervals->value[h];
                const uint32_t s = it->intervals->start[h], e = it->intervals->end[h];
                if (isnan(v) || (ctx.invert ? !(v < cut) : !(v >= cut))) continue;
                if (ctx.open && s - ctx.end <= ctx.gap) {
                    ctx.end = max(ctx.end, e);
                    ctx.best = ctx.invert ? min(ctx.best, v) : max(ctx.best, v);
                } else {
                    regions_emit(&ctx);
                    ctx.open = true;
                    ctx.start = s;
                    ctx.end = e;
                    ctx.best = v;
                }
            }
            it = bwIteratorNext(it);
            if (it == NULL) goto regions_fail;
        }
        bwIteratorDestroy(it);
        regions_emit(&ctx);
    }
    if (fclose(fout) != 0) {
        fprintf(stderr, "[E::regions] Failed to close output stream: %s\n", strerror(errno));
        return EXIT_FAILURE;
    }
    fprintf(stderr, "[I::regions] Found %"PRId64" region(s)\n", ctx.n);
    bwClose(bw);
    bwCleanup();
    return EXIT_SUCCESS;

regions_fail:
    fprintf(stderr, "[E::regions] Error traversing bigWig\n");
    abort_text_output(fout, outfn);
    return EXIT_FAILURE;
}

// cor -------------------------------------------------------------------------

static void help_cor(void) {
    printf(
        "bwtk v%s  Copyright (C) %s  Benjamin Jean-Marie Tremblay\n"
        "bwtk cor [options] -o <cor.tsv> <file1.bw> <file2.bw> [...]\n"
        "    -o    Output correlation matrix in TSV format (use '-' for stdout)\n"
        "    -w    Compare the mean scores of bins of this size (bp) [10000]\n"
        "    -b    Compare the mean scores of the ranges in a BED file instead ('-' for stdin)\n"
        "    -s    Use Spearman's rank correlation (default: Pearson's)\n"
        "    -n    Skip bins without signal in any input, and average over covered bases only\n"
        "    -h    Print this message and exit\n"
        "Only chromosomes in every input are used; bins with a nan mean in any input are skipped.\n"
        , BWTK_VERSION, BWTK_YEAR
    );
}

// Average ranks (ties share the mean of their ranks) of x, in place.
static const double *RANK_X;
static int cmp_rank(const void *a, const void *b) {
    double x = RANK_X[*(const size_t *) a], y = RANK_X[*(const size_t *) b];
    return (x > y) - (x < y);
}
static void rank_in_place(double *x, const size_t n) {
    size_t *order = alloc(sizeof(size_t) * max(n, 1));
    double *r = alloc(sizeof(double) * max(n, 1));
    for (size_t i = 0; i < n; i++) order[i] = i;
    RANK_X = x;
    qsort(order, n, sizeof(size_t), cmp_rank);
    for (size_t i = 0; i < n;) {
        size_t j = i + 1;
        while (j < n && x[order[j]] == x[order[i]]) j++;
        for (size_t k = i; k < j; k++) r[order[k]] = (double) (i + j + 1) / 2.0;
        i = j;
    }
    memcpy(x, r, sizeof(double) * n);
    free(order);
    free(r);
}

static double pearson(const double *x, const double *y, const size_t n) {
    double mx = 0, my = 0, sxy = 0, sxx = 0, syy = 0;
    for (size_t i = 0; i < n; i++) mx += x[i], my += y[i];
    mx /= (double) n;
    my /= (double) n;
    for (size_t i = 0; i < n; i++) {
        sxy += (x[i] - mx) * (y[i] - my);
        sxx += (x[i] - mx) * (x[i] - mx);
        syy += (y[i] - my) * (y[i] - my);
    }
    return sxy / sqrt(sxx * syy);
}

// Sum and covered bases of [beg, end) of one chromosome. Returns nonzero on error.
static int range_signal(bigWigFile_t *bw, char *chrom, const uint32_t beg, const uint32_t end, double *sum, uint64_t *cov) {
    *sum = 0;
    *cov = 0;
    if (beg >= end) return 0;
    bwOverlapIterator_t *it = bwOverlappingIntervalsIterator(bw, chrom, beg, end, BW_ITERATOR_CHUNKS);
    if (it == NULL) return 1;
    while (it->data) {
        for (uint32_t h = 0; h < it->intervals->l; h++) {
            uint32_t s = max(beg, it->intervals->start[h]), e = min(end, it->intervals->end[h]);
            *sum += (double) it->intervals->value[h] * (e - s);
            *cov += e - s;
        }
        it = bwIteratorNext(it);
        if (it == NULL) return 1;
    }
    bwIteratorDestroy(it);
    return 0;
}

static int cor(int argc, char **argv) {
    if (argc == 1) {
        fprintf(stderr, "[E::cor] No arguments provided\n");
        help_cor();
        return EXIT_FAILURE;
    }
    if (bwInit(1<<17) != 0) {
        fprintf(stderr, "[E::cor] Unable to init curl buffer\n");
        return EXIT_FAILURE;
    }
    char *outfn = NULL, *bedfn = NULL;
    uint32_t width = 10000;
    bool spearman = false, skip_empty = false;
    int opt;
    while ((opt = getopt(argc, argv, "o:w:b:snh")) != -1) {
        switch (opt) {
            case 'o': outfn = optarg; break;
            case 'b': bedfn = optarg; break;
            case 's': spearman = true; break;
            case 'n': skip_empty = true; break;
            case 'w':
                if (!parse_u32(optarg, &width) || width == 0) {
                    fprintf(stderr, "[E::cor] -w must be a positive integer\n");
                    return EXIT_FAILURE;
                }
                break;
            case 'h':
                help_cor();
                return EXIT_SUCCESS;
            default:
                return EXIT_FAILURE;
        }
    }
    if (outfn == NULL) {
        fprintf(stderr, "[E::cor] Missing -o\n");
        return EXIT_FAILURE;
    }
    const int n_bw = argc - optind;
    if (n_bw < 2) {
        fprintf(stderr, "[E::cor] Expected at least two input bigWigs\n");
        return EXIT_FAILURE;
    }
    bigWigFile_t **bw_in = alloc(sizeof(*bw_in) * n_bw);
    for (int i = 0; i < n_bw; i++) {
        bw_in[i] = open_bw_input(argv[optind + i], "cor");
        if (!bw_in[i]) return EXIT_FAILURE;
    }
    chromSizes_t *cs = consensusChroms(bw_in, n_bw);
    if (cs == NULL) return EXIT_FAILURE;

    // The bins (or BED ranges), in consensus chromosome order.
    bed_t *bed = NULL;
    if (bedfn != NULL) {
        bed = readBED(bedfn, false, 0, 0, 0);
        if (bed == NULL) return EXIT_FAILURE;
        bed_index(bed->data);
    }
    size_t n = 0, m = 1024;
    int *bin_chrom = alloc(sizeof(int) * m);
    uint32_t *bin_beg = alloc(sizeof(uint32_t) * m), *bin_end = alloc(sizeof(uint32_t) * m);
    for (int i = 0; i < cs->n; i++) {
        bedList_t *b = NULL;
        if (bed != NULL) {
            khint_t k = kh_get(bedHash, bed->data, cs->chroms[i]);
            if (k == kh_end(bed->data)) continue;
            b = &kh_val(bed->data, k);
        }
        const uint64_t nb = b ? (uint64_t) b->n : ((uint64_t) cs->sizes[i] + width - 1) / width;
        for (uint64_t j = 0; j < nb; j++) {
            if (n == m) {
                m *= 2;
                bin_chrom = realloc(bin_chrom, sizeof(int) * m);
                bin_beg = realloc(bin_beg, sizeof(uint32_t) * m);
                bin_end = realloc(bin_end, sizeof(uint32_t) * m);
                if (!bin_chrom || !bin_beg || !bin_end) {
                    fprintf(stderr, "[E::cor] Out of memory\n");
                    return EXIT_FAILURE;
                }
            }
            bin_chrom[n] = i;
            bin_beg[n] = b ? min(b->a[j].beg, cs->sizes[i]) : (uint32_t) (j * width);
            bin_end[n] = b ? min(b->a[j].end, cs->sizes[i]) : (uint32_t) min((j + 1) * width, (uint64_t) cs->sizes[i]);
            n++;
        }
    }
    if (bed != NULL && (int64_t) n < bed->n) {
        fprintf(stderr, "[W::cor] Using only %zu/%"PRId64" ranges (missing chroms)\n", n, bed->n);
    }

    // Mean score of every bin in every input; a bin is kept only if it can be used in all of them.
    double **v = alloc(sizeof(double *) * n_bw);
    bool *keep = alloc(sizeof(bool) * max(n, 1));
    for (size_t j = 0; j < n; j++) keep[j] = bin_end[j] > bin_beg[j];
    for (int i = 0; i < n_bw; i++) {
        v[i] = alloc(sizeof(double) * max(n, 1));
        for (size_t j = 0; j < n; j++) {
            double sum;
            uint64_t cov;
            if (!keep[j]) continue;
            if (range_signal(bw_in[i], cs->chroms[bin_chrom[j]], bin_beg[j], bin_end[j], &sum, &cov)) {
                fprintf(stderr, "[E::cor] Error traversing bigWig\n");
                return EXIT_FAILURE;
            }
            if (skip_empty && !cov) keep[j] = false;
            v[i][j] = skip_empty ? sum / (double) cov : sum / (double) (bin_end[j] - bin_beg[j]);
            if (isnan(v[i][j])) keep[j] = false;
        }
    }
    size_t n_keep = 0;
    for (size_t j = 0; j < n; j++) {
        if (!keep[j]) continue;
        for (int i = 0; i < n_bw; i++) v[i][n_keep] = v[i][j];
        n_keep++;
    }
    fprintf(stderr, "[I::cor] Using %zu/%zu %s\n", n_keep, n, bed ? "ranges" : "bins");
    if (n_keep < 2) {
        fprintf(stderr, "[E::cor] Need at least two usable %s\n", bed ? "ranges" : "bins");
        return EXIT_FAILURE;
    }
    if (spearman) {
        for (int i = 0; i < n_bw; i++) rank_in_place(v[i], n_keep);
    }

    for (int i = 0; i < n_bw; i++) {
        size_t j = 1;
        while (j < n_keep && v[i][j] == v[i][0]) j++;
        if (j == n_keep) {
            fprintf(stderr, "[W::cor] '%s' has the same %s in every %s, so its correlations are nan\n",
                    argv[optind + i], spearman ? "rank" : "mean", bed ? "range" : "bin");
        }
    }
    FILE *fout = open_text_output(outfn, "cor");
    if (fout == NULL) return EXIT_FAILURE;
    for (int i = 0; i < n_bw; i++) fprintf(fout, "\t%s", argv[optind + i]);
    fputc('\n', fout);
    for (int i = 0; i < n_bw; i++) {
        fputs(argv[optind + i], fout);
        for (int j = 0; j < n_bw; j++) {
            fprintf(fout, "\t%g", i == j ? 1.0 : pnan(pearson(v[i], v[j], n_keep)));
        }
        fputc('\n', fout);
    }
    if (fclose(fout) != 0) {
        fprintf(stderr, "[E::cor] Failed to close output stream: %s\n", strerror(errno));
        return EXIT_FAILURE;
    }
    for (int i = 0; i < n_bw; i++) {
        free(v[i]);
        bwClose(bw_in[i]);
    }
    free(v);
    free(keep);
    free(bin_chrom);
    free(bin_beg);
    free(bin_end);
    free(bw_in);
    freeChromSizes(cs);
    if (bed) freeBED(bed, true, true);
    bwCleanup();
    return EXIT_SUCCESS;
}

// info ------------------------------------------------------------------------

static void help_info(void) {
    printf(
        "bwtk v%s  Copyright (C) %s  Benjamin Jean-Marie Tremblay\n"
        "bwtk info [options] -i <file.bw>\n"
        "    -i    Input bigWig\n"
        "    -o    Output file [stdout]\n"
        "    -h    Print this message and exit\n"
        "Stats are for the whole file (from the header); 'bwtk score' gives them per chromosome.\n"
        , BWTK_VERSION, BWTK_YEAR
    );
}

static int info(int argc, char **argv) {
    if (argc == 1) {
        fprintf(stderr, "[E::info] No arguments provided\n");
        help_info();
        return EXIT_FAILURE;
    }
    if (bwInit(1<<17) != 0) {
        fprintf(stderr, "[E::info] Unable to init curl buffer\n");
        return EXIT_FAILURE;
    }
    char *in_path = NULL, *outfn = "-";
    int opt;
    while ((opt = getopt(argc, argv, "i:o:h")) != -1) {
        switch (opt) {
            case 'i': in_path = optarg; break;
            case 'o': outfn = optarg; break;
            case 'h':
                help_info();
                return EXIT_SUCCESS;
            default:
                return EXIT_FAILURE;
        }
    }
    if (in_path == NULL) {
        fprintf(stderr, "[E::info] Missing -i\n");
        return EXIT_FAILURE;
    }
    bigWigFile_t *bw = open_bw_input(in_path, "info");
    if (bw == NULL) return EXIT_FAILURE;
    FILE *fout = open_text_output(outfn, "info");
    if (fout == NULL) return EXIT_FAILURE;
    const bigWigHdr_t *h = bw->hdr;
    uint64_t genome = 0;
    for (int64_t i = 0; i < bw->cl->nKeys; i++) genome += bw->cl->len[i];
    const double n = (double) h->nBasesCovered;
    const double mean = n > 0 ? h->sumData / n : (double) NAN;
    const double var = n > 0 ? h->sumSquared / n - mean * mean : (double) NAN;
    fprintf(fout, "version\t%u\n", (unsigned) h->version);
    fprintf(fout, "chromosomes\t%"PRId64"\n", bw->cl->nKeys);
    fprintf(fout, "genome_size\t%"PRIu64"\n", genome);
    fprintf(fout, "bases_covered\t%"PRIu64"\n", h->nBasesCovered);
    fprintf(fout, "data_blocks\t%"PRIu64"\n", bw->idx ? bw->idx->nItems : 0);
    fprintf(fout, "min\t%g\n", n > 0 ? pnan(h->minVal) : (double) NAN);
    fprintf(fout, "max\t%g\n", n > 0 ? pnan(h->maxVal) : (double) NAN);
    fprintf(fout, "mean\t%g\n", pnan(mean));
    fprintf(fout, "sd\t%g\n", n > 0 ? pnan(sqrt(max(var, 0.0))) : (double) NAN);
    fprintf(fout, "sum\t%g\n", pnan(h->sumData));
    fprintf(fout, "zoom_levels\t%u\n", (unsigned) h->nLevels);
    fputs("zoom_sizes\t", fout);
    for (uint16_t i = 0; i < h->nLevels; i++) fprintf(fout, "%s%"PRIu32, i ? "," : "", h->zoomHdrs->level[i]);
    fputs(h->nLevels ? "\n" : ".\n", fout);
    bwClose(bw);
    bwCleanup();
    if (fclose(fout) != 0) {
        fprintf(stderr, "[E::info] Failed to close output stream: %s\n", strerror(errno));
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}

// bg2bw -----------------------------------------------------------------------

// One bedGraph row for -U, sorted by chrom.sizes order and then position.
typedef struct {
    uint32_t tid, start, end;
    float val;
} bg_rec_t;

#define lt_bg_rec(a, b) ((a).tid != (b).tid ? (a).tid < (b).tid : (a).start != (b).start ? (a).start < (b).start : (a).end < (b).end)
KSORT_INIT_STATIC(bg_rec_t, bg_rec_t, lt_bg_rec)

typedef struct {
    const char *name;
    int n;
    const char * const *ensembl, * const *ucsc;
    const uint32_t *sizes;
} preset_t;

// To add a preset genome, add a file to src/chromsizes/ and list it here.
#include "chromsizes/tair10.c"
#include "chromsizes/tair12.c"
#include "chromsizes/hg38.c"
#include "chromsizes/mm10.c"
#include "chromsizes/dm6.c"
static const preset_t *PRESETS[] = { &preset_tair10, &preset_tair12, &preset_hg38, &preset_mm10, &preset_dm6 };
#define N_PRESETS ((int) (sizeof(PRESETS) / sizeof(PRESETS[0])))
#define PRESET_GENOMES  "tair10, tair12, hg38, mm10, dm6"

static void help_bg2bw(void) {
    printf(
        "bwtk v%s  Copyright (C) %s  Benjamin Jean-Marie Tremblay\n"
        "bwtk bg2bw [options] -g <chrom.sizes> -i <file.bedGraph[.gz]> -o <file.bw>\n"
        "    -i    Input bedGraph (can be gzipped), use '-' for stdin\n"
        "    -o    Output bigWig\n"
        "    -g    Genome chrom.sizes or genome.fa.fai file, or a bigWig to copy them from\n"
        "    -p    Use a preset genome instead of -g [%s]\n"
        "    -u    When using -p, use UCSC-style names (default: Ensembl)\n"
        "    -S    Ignore chromosomes found in bedGraph but not chrom.sizes\n"
        "    -U    The bedGraph is unsorted: read it all into memory and sort it first\n"
        TRANSFORM_HELP
        "    -h    Print this message and exit\n"
        "Order of operations: a -> m -> l -> t -> T -> s\n"
        , BWTK_VERSION, BWTK_YEAR, PRESET_GENOMES
    );
}

static chromSizes_t *readChromSizes(gzFile cs) {
    chromSizes_t *chromSizes = alloc(sizeof(chromSizes_t));
    initChromSizes(chromSizes, CHROMSIZES_MEM);

    kstream_t *ks_cs = ks_init(cs);
    kstring_t str = { 0, 0, NULL };
    int dret, ks_len;
    int64_t line = 0;
    while ((ks_len = ks_getuntil(ks_cs, KS_SEP_LINE, &str, &dret)) >= 0) {
        line++;
        if (ks_len == 0) continue;
        char *f[2];
        int nf = split_fields(str.s, f, 2);
        if (nf == 0 || f[0][0] == '#') continue; // TODO: Maybe some sequences can start with #?
        uint32_t size;
        if (nf < 2) {
            fprintf(stderr, "[E::readChromSizes] Expected at least two columns in chrom.sizes (-g)\n");
            return NULL;
        }
        if (!parse_u32(f[1], &size)) {
            fprintf(stderr, "[E::readChromSizes] Invalid chromosome size on line %"PRId64" of chrom.sizes (-g): '%s'\n", line, f[1]);
            return NULL;
        }
        addChromSize(chromSizes, f[0], size);
    }
    if (!chromSizes->n) {
        fprintf(stderr, "[E::readChromSizes] Empty chrom.sizes file (-g)\n");
        return NULL;
    }
    ks_destroy(ks_cs);
    free(str.s);
    gzclose(cs);

    return chromSizes;
}

static chromSizes_t *chromSizesFromPreset(const char *preset, const bool ucsc) {
    for (int i = 0; i < N_PRESETS; i++) {
        const preset_t *p = PRESETS[i];
        if (strcmp(preset, p->name) != 0) continue;
        chromSizes_t *chromSizes = alloc(sizeof(chromSizes_t));
        for (int j = 0; j < p->n; j++) {
            addChromSize(chromSizes, ucsc ? p->ucsc[j] : p->ensembl[j], p->sizes[j]);
        }
        return chromSizes;
    }
    fprintf(stderr, "[E::chromSizesFromPreset] Unknown preset genome '%s' (available: %s)\n", preset, PRESET_GENOMES);
    return NULL;
}

static chromSizes_t *chromSizesFromBigWig(char *path) {
    bigWigFile_t *bw = open_bw_input(path, "bg2bw");
    if (bw == NULL) return NULL;
    chromSizes_t *chromSizes = alloc(sizeof(chromSizes_t));
    for (int64_t i = 0; i < bw->cl->nKeys; i++) {
        addChromSize(chromSizes, bw->cl->chrom[i], bw->cl->len[i]);
    }
    bwClose(bw);
    return chromSizes;
}

static int bg2bw(int argc, char **argv) {
    if (argc == 1) {
        fprintf(stderr, "[E::bg2bw] No arguments provided\n");
        help_bg2bw();
        return EXIT_FAILURE;
    }
    if (bwInit(1<<17) != 0) {
        fprintf(stderr, "[E::bg2bw] Unable to init curl buffer\n");
        return EXIT_FAILURE;
    }
    int opt;
    char *in_path = NULL, *out_path = NULL, *cs_path = NULL, *preset = NULL;
    bool ucsc = false;
    bool ignore_unknown_chr = false, unsorted = false;
    transform_t tf;
    transform_init(&tf);
    while ((opt = getopt(argc, argv, "i:o:g:p:uSU" TRANSFORM_OPTS "h")) != -1) {
        switch (opt) {
            case 'i': in_path = optarg; break;
            case 'o': out_path = optarg; break;
            case 'g': cs_path = optarg; break;
            case 'p': preset = optarg; break;
            case 'u': ucsc = true; break;
            case 'S': ignore_unknown_chr = true; break;
            case 'U': unsorted = true; break;
            case 'h':
                help_bg2bw();
                return EXIT_SUCCESS;
            default:
                if (parse_transform_opt(&tf, opt, optarg, "bg2bw") != 1) return EXIT_FAILURE;
        }
    }
    if (transform_check(&tf, "bg2bw")) return EXIT_FAILURE;
    if (in_path == NULL) {
        fprintf(stderr, "[E::bg2bw] Missing input (-i)\n");
        return EXIT_FAILURE;
    }
    if (out_path == NULL) {
        fprintf(stderr, "[E::bg2bw] Missing output (-o)\n");
        return EXIT_FAILURE;
    }
    if (cs_path == NULL && preset == NULL) {
        fprintf(stderr, "[E::bg2bw] Missing chrom.sizes (-g or -p)\n");
        return EXIT_FAILURE;
    }

    gzFile bg = strcmp(in_path, "-") ? gzopen(in_path, "r") : gzdopen(fileno(stdin), "r");
    if (bg == NULL) {
        fprintf(stderr, "[E::bg2bw] Unable to open input (-i) '%s'\n", in_path);
        return EXIT_FAILURE;
    }
    chromSizes_t *chromSizes;
    if (preset != NULL) {
        chromSizes = chromSizesFromPreset(preset, ucsc);
    } else if (bwIsBigWig(cs_path, NULL)) {
        chromSizes = chromSizesFromBigWig(cs_path);
    } else {
        gzFile cs = gzopen(cs_path, "r");
        if (cs == NULL) {
            fprintf(stderr, "[E::bg2bw] Unable to open chrom.sizes (-g) '%s'\n", cs_path);
            return EXIT_FAILURE;
        }
        chromSizes = readChromSizes(cs);
    }
    if (chromSizes == NULL) return EXIT_FAILURE;

    output_t out;
    if (output_open(&out, "bg2bw", out_path, false)) return EXIT_FAILURE;
    if (output_write_header(&out, chromSizes->chroms, chromSizes->sizes, chromSizes->n)) {
        goto bg2bw_fail;
    }

    // x: last row index seen for this chrom (-1 if none yet), y: chrom size
    khash_t(str_m) *bgChroms = kh_init(str_m);
    int absent;
    khint_t k;
    for (int i = 0; i < chromSizes->n; i++) {
        k = kh_put(str_m, bgChroms, chromSizes->chroms[i], &absent);
        if (absent == -1) {
            fprintf(stderr, "[E::bg2bw] Failed to create bgChroms hash table\n");
            goto bg2bw_fail;
        }
        // With -U the rows are sorted at the end, so x holds the chrom.sizes row instead.
        kh_val(bgChroms, k).x = unsorted ? i : -1;
        kh_val(bgChroms, k).y = (int64_t) chromSizes->sizes[i];
    }
    bg_rec_t *recs = NULL;
    size_t n_recs = 0, m_recs = 0;

    ranges_t *ranges = ranges_new();
    kstream_t *ks_bg = ks_init(bg);
    kstring_t str = { 0, 0, NULL };
    int dret, ks_len;
    char *chrom_last = NULL;
    const char *k_name = NULL;
    size_t k_len = 0;
    int64_t frow = 0, erow = 0;
    uint32_t end_last = 0;
    while ((ks_len = ks_getuntil(ks_bg, KS_SEP_LINE, &str, &dret)) >= 0) {
        frow++;
        if (ks_len == 0) continue;
        char *f[4];
        size_t f0_len;
        uint32_t start, end;
        float val;
        if (!parse_bg_line(str.s, &f[0], &f0_len, &start, &end, &val)) {
            int nf = split_fields(str.s, f, 4);
            if (nf == 0 || f[0][0] == '#' || is_header_line(f[0])) continue;
            if (nf < 4 || !parse_u32(f[1], &start) || !parse_u32(f[2], &end) || !parse_float(f[3], &val)) {
                fprintf(stderr, "[E::bg2bw] Error: Malformed bedGraph data on line %"PRId64"\n", frow);
                goto bg2bw_fail;
            }
            f0_len = strlen(f[0]);
        }
        // Most lines are on the same chromosome as the last one, so skip hashing the name again.
        if (k_name == NULL || f0_len != k_len || memcmp(f[0], k_name, f0_len) != 0) {
            k = kh_get(str_m, bgChroms, f[0]);
            k_name = k == kh_end(bgChroms) ? NULL : kh_key(bgChroms, k);
            k_len = k_name ? strlen(k_name) : 0;
        }
        if (k == kh_end(bgChroms)) {
            if (!ignore_unknown_chr) {
                fprintf(stderr, "[E::bg2bw] Found unknown chrom '%s' on line %"PRId64"\n", f[0], frow);
                goto bg2bw_fail;
            }
            continue;
        }
        erow++;
        val = apply_transform(&tf, val);
        if (unsorted) {
            if (end <= start || end > kh_val(bgChroms, k).y) {
                fprintf(stderr, "[E::bg2bw] Bad bedGraph range on line %"PRId64" (%s:%u-%u)\n", frow, f[0], start, end);
                goto bg2bw_fail;
            }
            if (n_recs == m_recs) {
                m_recs = m_recs ? m_recs * 2 : 1 << 16;
                bg_rec_t *tmp = realloc(recs, sizeof(bg_rec_t) * m_recs);
                if (tmp == NULL) {
                    fprintf(stderr, "[E::bg2bw] Out of memory reading the bedGraph for -U\n");
                    goto bg2bw_fail;
                }
                recs = tmp;
            }
            recs[n_recs++] = (bg_rec_t) { (uint32_t) kh_val(bgChroms, k).x, start, end, val };
            continue;
        }
        if (kh_val(bgChroms, k).x != -1 && kh_val(bgChroms, k).x < (erow - 1)) {
            fprintf(stderr, "[E::bg2bw] bedGraph file must be sorted (found out of order chroms), or use -U\n");
            goto bg2bw_fail;
        }
        kh_val(bgChroms, k).x = erow;
        if (end <= start) {
            fprintf(stderr, "[E::bg2bw] Bad bedGraph range on line %"PRId64" (start=%u end=%u)\n", frow, start, end);
            goto bg2bw_fail;
        }
        if (end > kh_val(bgChroms, k).y) {
            fprintf(stderr, "[E::bg2bw] bedGraph range extends beyond chromosome limit on line %"PRId64"\n", frow);
            fprintf(stderr, "[E::bg2bw] Range: %s:%u-%u\n", f[0], start, end);
            fprintf(stderr, "[E::bg2bw] Chromosome size: %"PRId64"\n", kh_val(bgChroms, k).y);
            goto bg2bw_fail;
        }
        char *chrom = (char *) kh_key(bgChroms, k);
        if (chrom == chrom_last && start < end_last) {
            fprintf(stderr, "[E::bg2bw] bedGraph must be sorted and/or not contain overlapping ranges (lines %"PRId64"-%"PRId64"), or use -U if unsorted\n", frow - 1, frow);
            goto bg2bw_fail;
        }
        ranges_push(&out, ranges, chrom, start, end, val);
        end_last = end;
        chrom_last = chrom;
    }
    free(str.s);
    ks_destroy(ks_bg);
    gzclose(bg);

    if (!erow) {
        fprintf(stderr, "[E::bg2bw] Failed to find any ranges in bedGraph\n");
        goto bg2bw_fail;
    }
    if (unsorted) {
        ks_introsort(bg_rec_t, n_recs, recs);
        for (size_t i = 0; i < n_recs; i++) {
            if (i && recs[i].tid == recs[i - 1].tid && recs[i].start < recs[i - 1].end) {
                fprintf(stderr, "[E::bg2bw] bedGraph contains overlapping ranges (%s:%u-%u and %s:%u-%u)\n",
                        chromSizes->chroms[recs[i].tid], recs[i - 1].start, recs[i - 1].end,
                        chromSizes->chroms[recs[i].tid], recs[i].start, recs[i].end);
                goto bg2bw_fail;
            }
            ranges_push(&out, ranges, chromSizes->chroms[recs[i].tid], recs[i].start, recs[i].end, recs[i].val);
        }
        free(recs);
    }
    ranges_flush(&out, ranges);

#ifdef DEBUG
    fprintf(stderr, "Read %"PRId64" ranges.\n", erow);
    fprintf(stderr, "Peak mem before indexing: %.2f MB\n", ((double) peak_mem() / 1024.0) / 1024.0);
#endif

    // TODO: Inside bwClose() is bwFinalize() -> constructZoomLevels(), which for a full
    // bedGraph increases the memory usage by 100x
    output_close(&out);
#ifdef DEBUG
    fprintf(stderr, "Peak mem after indexing: %.2f MB\n", ((double) peak_mem() / 1024.0) / 1024.0);
#endif
    transform_report(&tf, "bg2bw");

    ranges_free(ranges);
    freeChromSizes(chromSizes);
    kh_destroy(str_m, bgChroms);
    bwCleanup();

    return EXIT_SUCCESS;

bg2bw_fail:
    output_abort(&out);
    return EXIT_FAILURE;
}

// main ------------------------------------------------------------------------

static void help(void) {
    printf(
        "bwtk v%s  Copyright (C) %s  Benjamin Jean-Marie Tremblay\n"
        "Usage:  bwtk <subcommand> [options]\n"
        "Available subcommands:\n"
        "    bg2bw      Convert a bedGraph file to bigWig\n"
        "    adjust     Perform an operation on a bigWig\n"
        "    merge      Combine multiple bigWigs (mean, sum, min or max)\n"
        "    compare    Compare two bigWigs (log2 ratio, ratio or difference)\n"
        "    values     Return bigWig values from overlapping BED ranges\n"
        "    score      Get summary scores of bigWig values from BED ranges\n"
        "    regions    Write the regions with scores above (or below) a cutoff as BED\n"
        "    cor        Correlation between bigWigs, in bins or BED ranges\n"
        "    chroms     Print a chrom.sizes file from a bigWig header\n"
        "    info       Print a summary of a bigWig header\n"
        "    help       Print this message and exit\n"
        "    version    Print the version number and exit\n"
        "For subcommand usage, try: bwtk <subcommand> -h\n"
        , BWTK_VERSION, BWTK_YEAR
    );
}

int main(int argc, char **argv) {
    setlocale(LC_ALL, "C");
    signal(SIGPIPE, SIG_IGN);

    if (argc < 2) {
        fprintf(stderr, "[E::main] Missing subcommand, 'help' for usage\n");
        return EXIT_FAILURE;
    }
    if (strcmp(argv[1], "version") == 0) {
        printf("v%s\n", BWTK_VERSION);
        return EXIT_SUCCESS;
    } else if (strcmp(argv[1], "help") == 0) {
        help();
        return EXIT_SUCCESS;
    } else if (strcmp(argv[1], "bg2bw") == 0) {
        return bg2bw(argc - 1, argv + 1);
    } else if (strcmp(argv[1], "adjust") == 0) {
        return adjust(argc - 1, argv + 1);
    } else if (strcmp(argv[1], "merge") == 0) {
        return merge(argc - 1, argv + 1);
    } else if (strcmp(argv[1], "compare") == 0) {
        return compare(argc - 1, argv + 1);
    } else if (strcmp(argv[1], "values") == 0) {
        return values(argc - 1, argv + 1);
    } else if (strcmp(argv[1], "chroms") == 0) {
        return chromsizes(argc - 1, argv + 1);
    } else if (strcmp(argv[1], "score") == 0) {
        return score(argc - 1, argv + 1);
    } else if (strcmp(argv[1], "regions") == 0) {
        return regions(argc - 1, argv + 1);
    } else if (strcmp(argv[1], "cor") == 0) {
        return cor(argc - 1, argv + 1);
    } else if (strcmp(argv[1], "info") == 0) {
        return info(argc - 1, argv + 1);
    } else {
        fprintf(stderr, "[E::main] Unknown subcommand '%s'; try 'help' for usage\n", argv[1]);
        return EXIT_FAILURE;
    }

    return EXIT_SUCCESS;
}
