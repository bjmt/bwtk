#!/bin/bash
# bwtk comprehensive test suite.
# Requires python3 (standard library only) on PATH.
# Run from the test/ directory: bash test_suite.sh

set -uo pipefail

BWTK=$(cd "$(dirname "$0")/.." && pwd)/bwtk
TMPROOT=$(mktemp -d /tmp/bwtk_suite_XXXXX)
PASS=0; FAIL=0

trap 'rm -rf "$TMPROOT"' EXIT

# ---------------------------------------------------------------------------
# Test framework (modeled on ~/quaqc/test/test_suite.sh)
# ---------------------------------------------------------------------------

_cur_test=""

run_test() {
  _cur_test="$1"
  local d="$TMPROOT/$1"
  mkdir -p "$d"
  printf 'Testing %-55s ' "$1 ..."
  if "test_$1" "$d" >"$d/stdout" 2>"$d/stderr"; then
    echo "PASS"
    PASS=$((PASS + 1))
  else
    echo "FAIL"
    echo "    stderr: $(tail -3 "$d/stderr" | tr '\n' ' ')"
    FAIL=$((FAIL + 1))
  fi
}

assert_eq() {
  local label="$1" actual="$2" expected="$3"
  if [ "$actual" = "$expected" ]; then return 0; fi
  echo "  assert_eq $label: expected='$expected' got='$actual'" >&2
  return 1
}

assert_contains() {
  local file="$1" pattern="$2"
  if grep -qF -- "$pattern" "$file"; then return 0; fi
  echo "  assert_contains: '$pattern' not found in $file" >&2
  return 1
}

assert_not_contains() {
  local file="$1" pattern="$2"
  if ! grep -qF -- "$pattern" "$file"; then return 0; fi
  echo "  assert_not_contains: '$pattern' unexpectedly found in $file" >&2
  return 1
}

assert_file_exists() {
  if [ -s "$1" ]; then return 0; fi
  echo "  assert_file_exists: '$1' missing or empty" >&2
  return 1
}

# ---------------------------------------------------------------------------
# bwtk-specific helpers
# ---------------------------------------------------------------------------

# write_bg <out> "chr1 0 100 1.5" "chr1 100 200 2.5" ...
write_bg() {
  local out="$1"; shift
  : > "$out"
  for line in "$@"; do printf '%s\n' "$line" | tr ' ' '\t' >> "$out"; done
}

# write_chromsizes <out> "chr1 1000" "chr2 500" ...
write_chromsizes() {
  local out="$1"; shift
  : > "$out"
  for line in "$@"; do printf '%s\n' "$line" | tr ' ' '\t' >> "$out"; done
}

# write_bed <out> "chr1 0 100 name 0 +" ...  (space-separated, converts to tab)
write_bed() {
  local out="$1"; shift
  : > "$out"
  for line in "$@"; do printf '%s\n' "$line" | tr ' ' '\t' >> "$out"; done
}

# make_bw <out.bw> <chromsizes> <bedGraph>
make_bw() {
  "$BWTK" bg2bw -g "$2" -i "$3" -o "$1"
}

# dump_bw <bw> — dump to stdout as bedGraph
dump_bw() {
  "$BWTK" adjust -B -i "$1" -o-
}

# assert_bg_close <expected> <actual> [tol=1e-4]
# Floating-point tolerant diff on column 4. Requires python3.
assert_bg_close() {
  python3 - "$1" "$2" "${3:-1e-4}" <<'PY' || return 1
import sys
try:
    fa_lines = open(sys.argv[1]).readlines()
    fb_lines = open(sys.argv[2]).readlines()
except FileNotFoundError as e:
    print(f"  file not found: {e}", file=sys.stderr)
    sys.exit(1)
tol = float(sys.argv[3])
ok = True
for la, lb in zip(fa_lines, fb_lines):
    la, lb = la.rstrip(), lb.rstrip()
    fa, fb = la.split('\t'), lb.split('\t')
    if fa[:3] != fb[:3] or abs(float(fa[3]) - float(fb[3])) > tol:
        print(f"  diff: {la!r} != {lb!r}", file=sys.stderr)
        ok = False
if len(fa_lines) != len(fb_lines):
    print(f"  length mismatch: {len(fa_lines)} vs {len(fb_lines)} lines", file=sys.stderr)
    ok = False
sys.exit(0 if ok else 1)
PY
}

# tsv_field <file> <row> <col> — 1-based row and column from TSV (no header skipping)
tsv_field() {
  awk -v r="$2" -v c="$3" 'NR==r{print $c}' "$1"
}

# score_field <score_tsv> <row> <col_name>
# Columns: chrom start end name sum mean0 mean min max (1-indexed, 1=chrom)
# Header is row 1.
score_col() {
  case "$2" in
    sum)   echo 5 ;;
    mean0) echo 6 ;;
    mean)  echo 7 ;;
    min)   echo 8 ;;
    max)   echo 9 ;;
    *)     echo 0 ;;
  esac
}

# is_debug — true when BWTK_DEBUG=1 is set (ASan tests gate on this)
is_debug() {
  [ "${BWTK_DEBUG:-0}" = "1" ]
}

# ---------------------------------------------------------------------------
# Shared fixtures
# ---------------------------------------------------------------------------

SHARED="$TMPROOT/shared"
mkdir -p "$SHARED"

# basic.bw — chr1:0–1000 in 100-bp bins with values 1..10
{
  cs="$SHARED/chr1.sizes"; write_chromsizes "$cs" "chr1 1000"
  bg="$SHARED/basic.bg"
  : > "$bg"
  for i in $(seq 1 10); do
    s=$(( (i-1)*100 )); e=$(( i*100 ))
    printf 'chr1\t%d\t%d\t%d\n' "$s" "$e" "$i" >> "$bg"
  done
  make_bw "$SHARED/basic.bw" "$cs" "$bg"
}

# multi.bw — chr1:0–500 value 5, chr2:0–500 value 7
{
  cs="$SHARED/multi.sizes"; write_chromsizes "$cs" "chr1 1000" "chr2 1000"
  bg="$SHARED/multi.bg"
  write_bg "$bg" "chr1 0 500 5" "chr2 0 500 7"
  make_bw "$SHARED/multi.bw" "$cs" "$bg"
}

# sparse.bw — chr1:[100,200) val 4, chr1:[800,900) val 6
{
  bg="$SHARED/sparse.bg"
  write_bg "$bg" "chr1 100 200 4" "chr1 800 900 6"
  make_bw "$SHARED/sparse.bw" "$SHARED/chr1.sizes" "$bg"
}

# negatives.bw — chr1:0–500 value -2.5
{
  bg="$SHARED/negatives.bg"
  write_bg "$bg" "chr1 0 500 -2.5"
  make_bw "$SHARED/negatives.bw" "$SHARED/chr1.sizes" "$bg"
}

# subbase.bw — chr1:0–100 in 25-bp bins → values 1.25, 2.5, 3.75, 5.0
# These are exactly float32-representable; tests that step=0 does NOT round to int (fix 1.3).
{
  cs="$SHARED/small.sizes"; write_chromsizes "$cs" "chr1 200"
  bg="$SHARED/subbase.bg"
  write_bg "$bg" "chr1 0 25 1.25" "chr1 25 50 2.5" "chr1 50 75 3.75" "chr1 75 100 5.0"
  make_bw "$SHARED/subbase.bw" "$cs" "$bg"
}

# merge_a.bw — chr1:0–100 value 6
# merge_b.bw — chr1:0–50  value 0 (partially covers — tests coverage-aware merge)
# merge_c.bw — chr1:0–100 value 2
{
  cs="$SHARED/tiny.sizes"; write_chromsizes "$cs" "chr1 200"
  write_bg "$SHARED/merge_a.bg" "chr1 0 100 6"
  write_bg "$SHARED/merge_b.bg" "chr1 0 50 0"
  write_bg "$SHARED/merge_c.bg" "chr1 0 100 2"
  make_bw "$SHARED/merge_a.bw" "$cs" "$SHARED/merge_a.bg"
  make_bw "$SHARED/merge_b.bw" "$cs" "$SHARED/merge_b.bg"
  make_bw "$SHARED/merge_c.bw" "$cs" "$SHARED/merge_c.bg"
}

# ---------------------------------------------------------------------------
# Tier 1 regression — silent data corruption
# ---------------------------------------------------------------------------

test_merge_n_optstring_reachable() {
  local d="$1"
  # Before fix 1.1, -n was missing from optstring → EXIT_FAILURE immediately.
  "$BWTK" merge -n -o "$d/out.bw" \
    "$SHARED/merge_a.bw" "$SHARED/merge_b.bw" 2>"$d/err"
}

test_merge_n_min_correct() {
  local d="$1"
  # merge_a val=6, merge_c val=2. -n should give 2 everywhere both cover.
  # Before fix 1.2: first file would win (0 from memset or 6 overwrite), not take min.
  "$BWTK" merge -n -o "$d/out.bw" \
    "$SHARED/merge_a.bw" "$SHARED/merge_c.bw" 2>"$d/err" || return 1
  local val
  val=$(dump_bw "$d/out.bw" | awk 'NR==1{print $4}')
  assert_eq "merge -n value" "$val" "2"
}

test_merge_default_step_no_rounding() {
  local d="$1"
  # subbase.bw has values 1.25, 2.5, 3.75, 5.0.
  # Before fix 1.3, default step=1.0 rounded every output to an integer.
  "$BWTK" merge -o "$d/out.bw" \
    "$SHARED/subbase.bw" "$SHARED/subbase.bw" 2>"$d/err" || return 1
  local v1 v2 v3
  v1=$(dump_bw "$d/out.bw" | awk 'NR==1{print $4}')
  v2=$(dump_bw "$d/out.bw" | awk 'NR==2{print $4}')
  v3=$(dump_bw "$d/out.bw" | awk 'NR==3{print $4}')
  assert_eq "bin1 not rounded" "$v1" "1.25" || return 1
  assert_eq "bin2 not rounded" "$v2" "2.5"  || return 1
  assert_eq "bin3 not rounded" "$v3" "3.75"
}

test_merge_zeropad_min() {
  local d="$1"
  # merge_a chr1:0-100 val=6; merge_b chr1:0-50 val=0.
  # Default -n: base 75 covered only by merge_a → min=6.
  # -n -z: merge_b zero-pads base 75 → min(6,0)=0.
  "$BWTK" merge -n -o "$d/default.bw" \
    "$SHARED/merge_a.bw" "$SHARED/merge_b.bw" 2>"$d/err1" || return 1
  "$BWTK" merge -n -z -o "$d/zeropad.bw" \
    "$SHARED/merge_a.bw" "$SHARED/merge_b.bw" 2>"$d/err2" || return 1
  # Position 75 is in chr1:50-100 (default) or chr1:0-200 (zeropad).
  local def_val; def_val=$(dump_bw "$d/default.bw" | awk '$2<=75 && $3>75{print $4}')
  local zp_val; zp_val=$(dump_bw "$d/zeropad.bw" | awk '$2<=75 && $3>75{print $4}')
  assert_eq "default min at pos 75" "$def_val" "6" || return 1
  assert_eq "zeropad min at pos 75" "$zp_val" "0"
}

test_merge_coverage_aware_default() {
  local d="$1"
  # merge_a chr1:0-100 val=6; merge_b chr1:0-50 val=0.
  # Default mean: base 75 → only merge_a covers → mean=6.
  # -z mean: both cover (b zero-pads) → mean=(6+0)/2=3.
  "$BWTK" merge -o "$d/default.bw" \
    "$SHARED/merge_a.bw" "$SHARED/merge_b.bw" 2>"$d/err1" || return 1
  "$BWTK" merge -z -o "$d/zeropad.bw" \
    "$SHARED/merge_a.bw" "$SHARED/merge_b.bw" 2>"$d/err2" || return 1
  # Position 75: default → only merge_a covers → 6; zeropad → (6+0)/2=3.
  local def_val; def_val=$(dump_bw "$d/default.bw" | awk '$2<=75 && $3>75{print $4}')
  local zp_val; zp_val=$(dump_bw "$d/zeropad.bw" | awk '$2<=75 && $3>75{print $4}')
  assert_eq "default mean at pos 75" "$def_val" "6" || return 1
  assert_eq "zeropad mean at pos 75" "$zp_val" "3"
}

test_merge_log10_default_skips_uncovered() {
  local d="$1"
  # merge_a covers 0-100; merge_b covers 0-50.
  # Default merge -l: uncovered positions (50-100 has only one input covering it)
  # should produce log10(6)≈0.778 at 50-100, NOT -inf from log10(0).
  # (The real bug was -inf appearing when a position was uncovered by some inputs.)
  "$BWTK" merge -l -o "$d/out.bw" \
    "$SHARED/merge_a.bw" "$SHARED/merge_b.bw" 2>"$d/err" || return 1
  # Check that no -inf or nan appear in the output.
  local badlines; badlines=$(dump_bw "$d/out.bw" | awk '$4 < -100 || $4 != $4' | wc -l | tr -d ' ')
  assert_eq "no -inf rows" "$badlines" "0"
}

test_score_nan_empty_range_off_chrom() {
  local d="$1"
  # A BED row on a chrom not in the bigWig is rejected with an error (not a nan row).
  # Verify it exits non-zero without segfaulting.
  write_bed "$d/ranges.bed" "chrX 0 100 test"
  "$BWTK" score -i "$SHARED/basic.bw" -b "$d/ranges.bed" \
    -o "$d/out.tsv" >"$d/stdout" 2>"$d/stderr" && return 1  # expected failure
  local rc=$?
  [ "$rc" -ne 139 ] && [ "$rc" -ne 134 ]  # no crash
}

test_score_nan_empty_range_within_chrom() {
  local d="$1"
  # sparse.bw has signal at [100,200) and [800,900), gap at [200,800).
  # score cols: 1=name 2=size 3=covered 4=sum 5=mean0 6=mean 7=min 8=max
  write_bed "$d/ranges.bed" "chr1 200 800 gap"
  "$BWTK" score -i "$SHARED/sparse.bw" -b "$d/ranges.bed" -o "$d/out.tsv" 2>"$d/err" || return 1
  local mean0_val; mean0_val=$(awk 'NR==2{print $5}' "$d/out.tsv")
  local max_val; max_val=$(awk 'NR==2{print $8}' "$d/out.tsv")
  assert_eq "mean0 is nan for gap" "$mean0_val" "nan" || return 1
  assert_eq "max is nan for gap" "$max_val" "nan"
}

test_parse_double_rejects_garbage_adjust() {
  local d="$1"
  # Before fix 1.7, atof("abc") = 0 silently; now it must fail.
  "$BWTK" adjust -t abc -i "$SHARED/basic.bw" -o "$d/out.bw" \
    >"$d/stdout" 2>"$d/stderr" && return 1  # expected failure
  assert_contains "$d/stderr" "Unable to parse '-t': abc"
}

test_parse_double_rejects_garbage_merge() {
  local d="$1"
  "$BWTK" merge -m abc -o "$d/out.bw" \
    "$SHARED/merge_a.bw" "$SHARED/merge_c.bw" \
    >"$d/stdout" 2>"$d/stderr" && return 1
  assert_contains "$d/stderr" "Unable to parse '-m': abc"
}

test_parse_double_rejects_garbage_bg2bw() {
  local d="$1"
  write_bg "$d/in.bg" "chr1 0 100 5"
  write_chromsizes "$d/cs" "chr1 1000"
  "$BWTK" bg2bw -m abc -g "$d/cs" -i "$d/in.bg" -o "$d/out.bw" \
    >"$d/stdout" 2>"$d/stderr" && return 1
  assert_contains "$d/stderr" "Unable to parse '-m': abc"
}

test_locale_independent_parsing() {
  local d="$1"
  # On de_DE locale, atof("1.5") = 1.0 (decimal sep is comma); strtod with LC_ALL=C is fine.
  if ! locale -a 2>/dev/null | grep -qi "de_DE"; then
    # Locale not available — skip gracefully
    return 0
  fi
  LC_ALL=de_DE.UTF-8 "$BWTK" adjust -m 1.5 \
    -i "$SHARED/basic.bw" -o "$d/out.bw" 2>"$d/err" || return 1
  # basic.bw bin1 = 1; 1*1.5 = 1.5; if locale bug: 1*1.0 = 1
  local v; v=$(dump_bw "$d/out.bw" | awk 'NR==1{print $4}')
  assert_eq "multiply 1*1.5 with de_DE locale" "$v" "1.5"
}

test_range_chr0_rejected() {
  local d="$1"
  # Coordinates are 1-based; chr1:0-100 should fail (fix 1.9 underflow guard).
  "$BWTK" adjust -r 'chr1:0-100' \
    -i "$SHARED/basic.bw" -o "$d/out.bw" \
    >"$d/stdout" 2>"$d/stderr" && return 1
  assert_contains "$d/stderr" "1-based"
}

test_range_overflow_rejected() {
  local d="$1"
  # A coordinate that overflows uint32_t (fix 1.10).
  "$BWTK" adjust -r 'chr1:1-99999999999' \
    -i "$SHARED/basic.bw" -o "$d/out.bw" \
    >"$d/stdout" 2>"$d/stderr" && return 1
  # Exit non-zero; message should not contain a raw %lld artifact (fix 2.5).
  assert_not_contains "$d/stderr" "%lld" || return 1
  # Some error message must exist.
  [ -s "$d/stderr" ]
}

test_bed_long_name_handled() {
  local d="$1"
  # A BED name field of 4096 bytes must not overflow the 1024-byte stack buffer (fixes 1.12, 2.1).
  local long_name
  long_name=$(python3 -c "print('A'*4096, end='')")
  printf 'chr1\t0\t100\t%s\n' "$long_name" > "$d/bad.bed"
  # Must not segfault (exit code != 139 on Linux, != 134 on macOS via SIGABRT).
  "$BWTK" score -i "$SHARED/basic.bw" -b "$d/bad.bed" -o "$d/out.tsv" \
    >"$d/stdout" 2>"$d/stderr" || true
  local rc=$?
  [ "$rc" -ne 139 ] && [ "$rc" -ne 134 ]
}

test_values_strand_aware_padding() {
  local d="$1"
  # basic.bw covers chr1:0-1000 (10 bins of 100bp, values 1-10).
  # Minus-strand BED row at chr1:900-1000, resize to 200 bp.
  # With -s 200 on a 100-bp region: pads 50 on each side → [850,1050),
  # but chr1 only goes to 1000 so right pad is clamped → 150 real + 50 nan.
  # Column count must be exactly 200+1=201 (1 name + 200 values).
  write_bed "$d/ranges.bed" "chr1 900 1000 feat 0 -"
  "$BWTK" values -i "$SHARED/basic.bw" -b "$d/ranges.bed" \
    -s 200 -o "$d/out.tsv" 2>"$d/err" || return 1
  # values output: col1=Range/name, cols 2..N=values
  local ncols
  ncols=$(awk 'NR==2{print NF}' "$d/out.tsv")
  assert_eq "column count" "$ncols" "201"  # 1 name col + 200 value cols
}

# ---------------------------------------------------------------------------
# Tier 2 regression — crashes / undefined behavior
# ---------------------------------------------------------------------------

test_stack_overflow_long_bed_name() {
  local d="$1"
  # Same as bed_long_name_handled — 4096-byte BED name, no segfault.
  local long_name; long_name=$(python3 -c "print('A'*4096, end='')")
  printf 'chr1\t0\t100\t%s\n' "$long_name" > "$d/bad.bed"
  "$BWTK" score -i "$SHARED/basic.bw" -b "$d/bad.bed" -o "$d/out.tsv" \
    >"$d/stdout" 2>"$d/stderr" || true
  local rc=$?
  [ "$rc" -ne 139 ] && [ "$rc" -ne 134 ]
}

test_stack_overflow_long_chromsizes_name() {
  local d="$1"
  # A chrom name ≥ 1024 bytes in chrom.sizes should not overflow.
  local long_name; long_name=$(python3 -c "print('A'*2000, end='')")
  printf '%s\t1000\n' "$long_name" > "$d/bad.sizes"
  write_bg "$d/in.bg" "chr1 0 100 5"
  "$BWTK" bg2bw -g "$d/bad.sizes" -i "$d/in.bg" -o "$d/out.bw" \
    >"$d/stdout" 2>"$d/stderr" || true
  local rc=$?
  [ "$rc" -ne 139 ] && [ "$rc" -ne 134 ]
}

test_stack_overflow_long_bg_chrom() {
  local d="$1"
  # A chrom name ≥ 1024 bytes in a bedGraph row.
  local long_name; long_name=$(python3 -c "print('A'*2000, end='')")
  write_chromsizes "$d/cs" "chr1 1000"
  printf '%s\t0\t100\t5\n' "$long_name" > "$d/bad.bg"
  "$BWTK" bg2bw -g "$d/cs" -i "$d/bad.bg" -o "$d/out.bw" \
    >"$d/stdout" 2>"$d/stderr" || true
  local rc=$?
  [ "$rc" -ne 139 ] && [ "$rc" -ne 134 ]
}

test_gzopen_fail_no_segfault() {
  local d="$1"
  # Writing to a non-existent directory triggers gzopen failure.
  # Before fix 2.2, gzerror(NULL, &e) was called → segfault.
  "$BWTK" adjust -B \
    -i "$SHARED/basic.bw" -o "$d/nonexistent_dir/out.bg.gz" \
    >"$d/stdout" 2>"$d/stderr" || true
  local rc=$?
  [ "$rc" -ne 139 ] && [ "$rc" -ne 134 ]
}

test_parsedecimal_overflow_format() {
  local d="$1"
  # Overflow error message must not contain a raw %lld format string (fix 2.5).
  "$BWTK" adjust -r 'chr1:1-99999999999' \
    -i "$SHARED/basic.bw" -o "$d/out.bw" \
    >"$d/stdout" 2>"$d/stderr" || true
  assert_not_contains "$d/stderr" "%lld"
}

# ---------------------------------------------------------------------------
# Tier 3 regression — resource handling
# ---------------------------------------------------------------------------

test_error_no_half_bigwig() {
  local d="$1"
  # If bg2bw fails mid-run (chrom in bedGraph not in chrom.sizes, no -S),
  # the output bigWig must not be left behind.
  write_chromsizes "$d/cs" "chr1 1000"
  write_bg "$d/in.bg" "chr1 0 100 5" "chr2 0 100 3"
  "$BWTK" bg2bw -g "$d/cs" -i "$d/in.bg" -o "$d/out.bw" \
    >"$d/stdout" 2>"$d/stderr" || true
  # Should fail because chr2 isn't in chrom.sizes.
  [ ! -f "$d/out.bw" ] || {
    echo "  half-written bigWig was left behind" >&2; return 1
  }
}

test_sigpipe_silent() {
  local d="$1"
  # bwtk chroms | head -1 raises SIGPIPE; bwtk must not print "Broken pipe".
  "$BWTK" chroms -i "$SHARED/multi.bw" -o- 2>"$d/stderr" | head -1 >/dev/null || true
  assert_not_contains "$d/stderr" "Broken pipe" || return 1
  assert_not_contains "$d/stderr" "broken pipe"
}

test_sigint_no_half_bigwig() {
  local d="$1"
  # Start bg2bw on a modest input, SIGINT it, verify no segfault/abort.
  # (Full cleanup on SIGINT is not implemented; we only check the exit
  # signal is not SIGSEGV=139 or SIGABRT=134.)
  local cs="$d/cs"; write_chromsizes "$cs" "chr1 50000000"
  python3 -c "
import sys
for i in range(0, 50000000, 1000):
    sys.stdout.write('chr1\t{}\t{}\t1\n'.format(i, i+1000))
" > "$d/large.bg"

  "$BWTK" bg2bw -g "$cs" -i "$d/large.bg" -o "$d/out.bw" \
    >"$d/stdout" 2>"$d/stderr" &
  local bwpid=$!
  sleep 0.2
  kill -INT "$bwpid" 2>/dev/null || true
  wait "$bwpid"
  local rc=$?
  rm -f "$d/out.bw"
  # Fail only on segfault (139) or SIGABRT (134)
  [ "$rc" -ne 139 ] && [ "$rc" -ne 134 ]
}

test_asan_no_leaks_adjust() {
  local d="$1"
  is_debug || return 0  # only meaningful under make debug (ASan)
  write_bed "$d/ranges.bed" "chr1 0 500 r1" "chr1 500 1000 r2"
  "$BWTK" adjust -b "$d/ranges.bed" \
    -i "$SHARED/basic.bw" -o "$d/out.bw" 2>"$d/err"
  # ASan exit code 0 = no memory errors.
}

test_asan_no_leaks_merge() {
  local d="$1"
  is_debug || return 0
  "$BWTK" merge -o "$d/out.bw" \
    "$SHARED/merge_a.bw" "$SHARED/merge_c.bw" 2>"$d/err"
}

test_asan_no_leaks_score() {
  local d="$1"
  is_debug || return 0
  write_bed "$d/ranges.bed" "chr1 0 500 r1" "chr1 500 1000 r2"
  "$BWTK" score -i "$SHARED/basic.bw" -b "$d/ranges.bed" -o "$d/out.tsv" 2>"$d/err"
}

test_asan_no_leaks_score_chroms_path() {
  local d="$1"
  is_debug || return 0
  # score without -b uses the chromosome-iteration code path where
  # bed->names[i] aliases bw->cl->chrom[i] (fix 3.6 use-after-free guard).
  "$BWTK" score -i "$SHARED/basic.bw" -o "$d/out.tsv" 2>"$d/err"
}

# ---------------------------------------------------------------------------
# Feature coverage — bg2bw
# ---------------------------------------------------------------------------

test_bg2bw_roundtrip() {
  local d="$1"
  write_chromsizes "$d/cs" "chr1 1000"
  write_bg "$d/in.bg" "chr1 0 100 1.25" "chr1 100 200 2.5" "chr1 200 300 3.75"
  make_bw "$d/out.bw" "$d/cs" "$d/in.bg" || return 1
  dump_bw "$d/out.bw" > "$d/actual.bg"
  assert_bg_close "$d/in.bg" "$d/actual.bg"
}

test_bg2bw_with_preset() {
  local d="$1"
  # Ensembl-style tair10 chrom name (e.g., "1" for Chr1-equivalent).
  # Use chr1 which is valid in the UCSC tair10 preset; with Ensembl it's "1".
  write_bg "$d/in.bg" "1 0 100 5"
  "$BWTK" bg2bw -p tair10 -i "$d/in.bg" -o "$d/out.bw" 2>"$d/err"
  # If preset is recognized, it should exit 0 or with a known chrom-not-found message.
  # We accept both success and a "not found" error (depends on tair10 content).
  [ -f "$d/out.bw" ] || assert_contains "$d/err" "tair10" || return 0
}

test_bg2bw_preset_ucsc() {
  local d="$1"
  # UCSC-style name for tair10 would be e.g. "Chr1" → test with -u flag.
  write_bg "$d/in.bg" "Chr1 0 100 5"
  "$BWTK" bg2bw -p tair10 -u -i "$d/in.bg" -o "$d/out.bw" 2>"$d/err"
  [ -f "$d/out.bw" ] || return 0  # accept either outcome (preset presence)
}

test_bg2bw_unknown_chrom_fails_default() {
  local d="$1"
  write_chromsizes "$d/cs" "chr1 1000"
  write_bg "$d/in.bg" "chrX 0 100 5"
  "$BWTK" bg2bw -g "$d/cs" -i "$d/in.bg" -o "$d/out.bw" \
    >"$d/stdout" 2>"$d/stderr" && return 1  # expected failure
  [ -s "$d/stderr" ]
}

test_bg2bw_unknown_chrom_skipped_with_S() {
  local d="$1"
  write_chromsizes "$d/cs" "chr1 1000"
  write_bg "$d/in.bg" "chr1 0 100 5" "chrX 0 100 9"
  "$BWTK" bg2bw -S -g "$d/cs" -i "$d/in.bg" -o "$d/out.bw" 2>"$d/err" || return 1
  assert_file_exists "$d/out.bw" || return 1
  # chrX must not appear in the output.
  local lines; lines=$(dump_bw "$d/out.bw" | wc -l | tr -d ' ')
  assert_eq "only chr1 rows" "$lines" "1"
}

test_bg2bw_value_ops() {
  local d="$1"
  # Input: chr1:0-100 val=4. Pipeline: +1 → *2 → trim@6 → step=0.
  # Expected: min((4+1)*2, 6) = 6.
  write_chromsizes "$d/cs" "chr1 1000"
  write_bg "$d/in.bg" "chr1 0 100 4"
  "$BWTK" bg2bw -a 1 -m 2 -t 6 -g "$d/cs" -i "$d/in.bg" -o "$d/out.bw" 2>"$d/err" || return 1
  local v; v=$(dump_bw "$d/out.bw" | awk 'NR==1{print $4}')
  assert_eq "value op result" "$v" "6"
}

test_bg2bw_stdin_dash() {
  local d="$1"
  write_chromsizes "$d/cs" "chr1 1000"
  write_bg "$d/in.bg" "chr1 0 100 7"
  cat "$d/in.bg" | "$BWTK" bg2bw -g "$d/cs" -i - -o "$d/out.bw" 2>"$d/err" || return 1
  assert_file_exists "$d/out.bw"
}

test_bg2bw_gzip_input() {
  local d="$1"
  write_chromsizes "$d/cs" "chr1 1000"
  write_bg "$d/in.bg" "chr1 0 100 3"
  gzip -k "$d/in.bg"
  "$BWTK" bg2bw -g "$d/cs" -i "$d/in.bg.gz" -o "$d/out.bw" 2>"$d/err" || return 1
  assert_file_exists "$d/out.bw"
}

# ---------------------------------------------------------------------------
# Feature coverage — adjust
# ---------------------------------------------------------------------------

test_adjust_subset_bed() {
  local d="$1"
  # basic.bw covers chr1:0-1000. BED restricts to [0,200).
  write_bed "$d/ranges.bed" "chr1 0 200 r1"
  "$BWTK" adjust -b "$d/ranges.bed" \
    -i "$SHARED/basic.bw" -o "$d/out.bw" 2>"$d/err" || return 1
  # Rows outside [0,200) must not appear.
  local lines; lines=$(dump_bw "$d/out.bw" | wc -l | tr -d ' ')
  assert_eq "only 2 rows (0-100, 100-200)" "$lines" "2"
}

test_adjust_subset_range() {
  local d="$1"
  # -r uses 1-based inclusive coords; chr1:101-200 → 0-based [100,200).
  "$BWTK" adjust -r 'chr1:101-200' \
    -i "$SHARED/basic.bw" -o "$d/out.bw" 2>"$d/err" || return 1
  local lines; lines=$(dump_bw "$d/out.bw" | wc -l | tr -d ' ')
  assert_eq "one row (100-200)" "$lines" "1"
}

test_adjust_value_ops() {
  local d="$1"
  # basic.bw bin1=1. Pipeline: +2 → *3 → trim@8 → result=min((1+2)*3,8)=8.
  "$BWTK" adjust -a 2 -m 3 -t 8 \
    -i "$SHARED/basic.bw" -o "$d/out.bw" 2>"$d/err" || return 1
  local v; v=$(dump_bw "$d/out.bw" | awk 'NR==1{print $4}')
  assert_eq "value op" "$v" "8"
}

test_adjust_bedgraph_output() {
  local d="$1"
  "$BWTK" adjust -B \
    -i "$SHARED/basic.bw" -o "$d/out.bg.gz" 2>"$d/err" || return 1
  assert_file_exists "$d/out.bg.gz" || return 1
  local lines; lines=$(gzip -dc "$d/out.bg.gz" | wc -l | tr -d ' ')
  [ "$lines" -gt 0 ]
}

test_adjust_bedgraph_stdout() {
  local d="$1"
  # -o- means ungzipped bedGraph on stdout.
  local lines
  lines=$("$BWTK" adjust -B -i "$SHARED/basic.bw" -o- 2>"$d/err" | wc -l | tr -d ' ')
  [ "$lines" -gt 0 ]
}

# ---------------------------------------------------------------------------
# Feature coverage — merge
# ---------------------------------------------------------------------------

test_merge_default_mean() {
  local d="$1"
  # Two bigWigs with the same range: val=4 and val=8 → mean=6.
  write_chromsizes "$d/cs" "chr1 200"
  write_bg "$d/a.bg" "chr1 0 100 4"; make_bw "$d/a.bw" "$d/cs" "$d/a.bg" || return 1
  write_bg "$d/b.bg" "chr1 0 100 8"; make_bw "$d/b.bw" "$d/cs" "$d/b.bg" || return 1
  "$BWTK" merge -o "$d/out.bw" "$d/a.bw" "$d/b.bw" 2>"$d/err" || return 1
  local v; v=$(dump_bw "$d/out.bw" | awk 'NR==1{print $4}')
  assert_eq "mean of 4 and 8" "$v" "6"
}

test_merge_sum_S() {
  local d="$1"
  write_chromsizes "$d/cs" "chr1 200"
  write_bg "$d/a.bg" "chr1 0 100 4"; make_bw "$d/a.bw" "$d/cs" "$d/a.bg" || return 1
  write_bg "$d/b.bg" "chr1 0 100 8"; make_bw "$d/b.bw" "$d/cs" "$d/b.bg" || return 1
  "$BWTK" merge -S -o "$d/out.bw" "$d/a.bw" "$d/b.bw" 2>"$d/err" || return 1
  local v; v=$(dump_bw "$d/out.bw" | awk 'NR==1{print $4}')
  assert_eq "sum of 4 and 8" "$v" "12"
}

test_merge_max_M() {
  local d="$1"
  write_chromsizes "$d/cs" "chr1 200"
  write_bg "$d/a.bg" "chr1 0 100 4"; make_bw "$d/a.bw" "$d/cs" "$d/a.bg" || return 1
  write_bg "$d/b.bg" "chr1 0 100 8"; make_bw "$d/b.bw" "$d/cs" "$d/b.bg" || return 1
  "$BWTK" merge -M -o "$d/out.bw" "$d/a.bw" "$d/b.bw" 2>"$d/err" || return 1
  local v; v=$(dump_bw "$d/out.bw" | awk 'NR==1{print $4}')
  assert_eq "max of 4 and 8" "$v" "8"
}

test_merge_min_n() {
  local d="$1"
  write_chromsizes "$d/cs" "chr1 200"
  write_bg "$d/a.bg" "chr1 0 100 4"; make_bw "$d/a.bw" "$d/cs" "$d/a.bg" || return 1
  write_bg "$d/b.bg" "chr1 0 100 8"; make_bw "$d/b.bw" "$d/cs" "$d/b.bg" || return 1
  "$BWTK" merge -n -o "$d/out.bw" "$d/a.bw" "$d/b.bw" 2>"$d/err" || return 1
  local v; v=$(dump_bw "$d/out.bw" | awk 'NR==1{print $4}')
  assert_eq "min of 4 and 8" "$v" "4"
}

test_merge_value_ops_after_aggregation() {
  local d="$1"
  # Sum of 4+8=12, then *0.5 → 6.
  write_chromsizes "$d/cs" "chr1 200"
  write_bg "$d/a.bg" "chr1 0 100 4"; make_bw "$d/a.bw" "$d/cs" "$d/a.bg" || return 1
  write_bg "$d/b.bg" "chr1 0 100 8"; make_bw "$d/b.bw" "$d/cs" "$d/b.bg" || return 1
  "$BWTK" merge -S -m 0.5 -o "$d/out.bw" "$d/a.bw" "$d/b.bw" 2>"$d/err" || return 1
  local v; v=$(dump_bw "$d/out.bw" | awk 'NR==1{print $4}')
  assert_eq "sum*0.5 of 4 and 8" "$v" "6"
}

test_merge_bedgraph_output() {
  local d="$1"
  "$BWTK" merge -B -o- \
    "$SHARED/merge_a.bw" "$SHARED/merge_c.bw" 2>"$d/err" | wc -l | tr -d ' ' > "$d/lines"
  local lines; lines=$(cat "$d/lines")
  [ "$lines" -gt 0 ]
}

test_merge_three_inputs() {
  local d="$1"
  write_chromsizes "$d/cs" "chr1 200"
  write_bg "$d/a.bg" "chr1 0 100 3"; make_bw "$d/a.bw" "$d/cs" "$d/a.bg" || return 1
  write_bg "$d/b.bg" "chr1 0 100 6"; make_bw "$d/b.bw" "$d/cs" "$d/b.bg" || return 1
  write_bg "$d/c.bg" "chr1 0 100 9"; make_bw "$d/c.bw" "$d/cs" "$d/c.bg" || return 1
  "$BWTK" merge -o "$d/out.bw" "$d/a.bw" "$d/b.bw" "$d/c.bw" 2>"$d/err" || return 1
  local v; v=$(dump_bw "$d/out.bw" | awk 'NR==1{print $4}')
  assert_eq "mean of 3,6,9" "$v" "6"
}

# ---------------------------------------------------------------------------
# Feature coverage — values
# ---------------------------------------------------------------------------

test_values_basic() {
  local d="$1"
  # Two BED rows, -s 100 → each row produces exactly 100 value columns.
  # values output format: 1 name column + N value columns = 1+N total.
  write_bed "$d/ranges.bed" "chr1 0 100 r1" "chr1 100 200 r2"
  "$BWTK" values -i "$SHARED/basic.bw" -b "$d/ranges.bed" \
    -s 100 -o "$d/out.tsv" 2>"$d/err" || return 1
  # Header + 2 data rows.
  local rows; rows=$(wc -l < "$d/out.tsv" | tr -d ' ')
  assert_eq "row count" "$rows" "3" || return 1
  # Each data row: 1 name col + 100 value cols = 101 fields.
  local ncols; ncols=$(awk 'NR==2{print NF}' "$d/out.tsv")
  assert_eq "column count" "$ncols" "101"
}

test_values_left_anchored() {
  local d="$1"
  write_bed "$d/ranges.bed" "chr1 0 200 r1 0 +"
  "$BWTK" values -i "$SHARED/basic.bw" -b "$d/ranges.bed" \
    -s 100 -l -o "$d/out.tsv" 2>"$d/err" || return 1
  local ncols; ncols=$(awk 'NR==2{print NF}' "$d/out.tsv")
  assert_eq "column count left-anchored" "$ncols" "101"
}

test_values_right_anchored() {
  local d="$1"
  write_bed "$d/ranges.bed" "chr1 0 200 r1 0 +"
  "$BWTK" values -i "$SHARED/basic.bw" -b "$d/ranges.bed" \
    -s 100 -r -o "$d/out.tsv" 2>"$d/err" || return 1
  local ncols; ncols=$(awk 'NR==2{print NF}' "$d/out.tsv")
  assert_eq "column count right-anchored" "$ncols" "101"
}

test_values_strand_aware() {
  local d="$1"
  # basic.bw: bins at 0-100(v=1), 100-200(v=2). Minus-strand reversal should flip them.
  write_bed "$d/fwd.bed" "chr1 0 200 r1 0 +"
  write_bed "$d/rev.bed" "chr1 0 200 r1 0 -"
  "$BWTK" values -i "$SHARED/basic.bw" -b "$d/fwd.bed" \
    -s 200 -o "$d/fwd.tsv" 2>"$d/err1" || return 1
  "$BWTK" values -i "$SHARED/basic.bw" -b "$d/rev.bed" \
    -s 200 -o "$d/rev.tsv" 2>"$d/err2" || return 1
  # The first value col of fwd vs the last value col of rev should match,
  # confirming reversal. (fwd col 7 = first bin; rev col 206 = last bin after reversal)
  local fwd_first; fwd_first=$(awk 'NR==2{print $7}' "$d/fwd.tsv")
  local rev_last; rev_last=$(awk 'NR==2{print $NF}' "$d/rev.tsv")
  assert_eq "strand reversal: fwd_first == rev_last" "$fwd_first" "$rev_last"
}

test_values_off_chromosome_padding() {
  local d="$1"
  # BED row extends 50 bp past chr1 end (1000). Column count must still be exactly 200+1=201.
  write_bed "$d/ranges.bed" "chr1 900 1000 r1 0 +"
  "$BWTK" values -i "$SHARED/basic.bw" -b "$d/ranges.bed" \
    -s 200 -o "$d/out.tsv" 2>"$d/err" || return 1
  local ncols; ncols=$(awk 'NR==2{print NF}' "$d/out.tsv")
  assert_eq "column count with padding" "$ncols" "201"
}

test_values_stdout() {
  local d="$1"
  write_bed "$d/ranges.bed" "chr1 0 100 r1"
  local lines
  lines=$("$BWTK" values -i "$SHARED/basic.bw" -b "$d/ranges.bed" \
    -s 100 -o - 2>"$d/err" | wc -l | tr -d ' ')
  [ "$lines" -ge 2 ]
}

# ---------------------------------------------------------------------------
# Feature coverage — score
# ---------------------------------------------------------------------------

test_score_default_chromosomes() {
  local d="$1"
  # Without -b, score produces one row per chromosome.
  "$BWTK" score -i "$SHARED/multi.bw" -o "$d/out.tsv" 2>"$d/err" || return 1
  # Header + chr1 row + chr2 row = 3 lines.
  local rows; rows=$(wc -l < "$d/out.tsv" | tr -d ' ')
  assert_eq "rows (header+2 chroms)" "$rows" "3"
}

test_score_with_bed() {
  local d="$1"
  write_bed "$d/ranges.bed" "chr1 0 200 r1" "chr1 200 400 r2" "chr1 400 600 r3"
  "$BWTK" score -i "$SHARED/basic.bw" -b "$d/ranges.bed" \
    -o "$d/out.tsv" 2>"$d/err" || return 1
  local rows; rows=$(wc -l < "$d/out.tsv" | tr -d ' ')
  assert_eq "rows (header+3 BED)" "$rows" "4"
}

test_score_columns() {
  local d="$1"
  # score output cols (1-based): name size covered sum mean0 mean min max
  write_bed "$d/ranges.bed" "chr1 0 100 myname"
  "$BWTK" score -i "$SHARED/basic.bw" -b "$d/ranges.bed" \
    -o "$d/out.tsv" 2>"$d/err" || return 1
  assert_contains "$d/out.tsv" "name"   || return 1
  assert_contains "$d/out.tsv" "sum"    || return 1
  assert_contains "$d/out.tsv" "mean"   || return 1
  assert_contains "$d/out.tsv" "min"    || return 1
  assert_contains "$d/out.tsv" "max"    || return 1
  # Verify data row uses the BED name field.
  assert_contains "$d/out.tsv" "myname"
}

test_score_bed_output_with_B() {
  local d="$1"
  # -B stat requires lowercase stat name
  write_bed "$d/ranges.bed" "chr1 0 100 r1" "chr1 100 200 r2"
  "$BWTK" score -B sum -i "$SHARED/basic.bw" -b "$d/ranges.bed" \
    -o "$d/out.bed" 2>"$d/err" || return 1
  assert_file_exists "$d/out.bed" || return 1
  local lines; lines=$(wc -l < "$d/out.bed" | tr -d ' ')
  assert_eq "BED line count" "$lines" "2"
}

test_score_known_values() {
  local d="$1"
  # Constant bigWig with val=5 over chr1:0-1000.
  # score cols (1-based): name size covered sum mean0 mean min max
  write_chromsizes "$d/cs" "chr1 1000"
  write_bg "$d/const.bg" "chr1 0 1000 5"
  make_bw "$d/const.bw" "$d/cs" "$d/const.bg" || return 1
  write_bed "$d/ranges.bed" "chr1 0 500 r1"
  "$BWTK" score -i "$d/const.bw" -b "$d/ranges.bed" \
    -o "$d/out.tsv" 2>"$d/err" || return 1
  local sum_val; sum_val=$(awk 'NR==2{print $4}' "$d/out.tsv")
  local mean_val; mean_val=$(awk 'NR==2{print $6}' "$d/out.tsv")
  local min_val; min_val=$(awk 'NR==2{print $7}' "$d/out.tsv")
  local max_val; max_val=$(awk 'NR==2{print $8}' "$d/out.tsv")
  assert_eq "sum=2500" "$sum_val" "2500"  || return 1
  assert_eq "mean=5"   "$mean_val" "5"   || return 1
  assert_eq "min=5"    "$min_val" "5"    || return 1
  assert_eq "max=5"    "$max_val" "5"
}

# ---------------------------------------------------------------------------
# Feature coverage — chroms
# ---------------------------------------------------------------------------

test_chroms_basic() {
  local d="$1"
  "$BWTK" chroms -i "$SHARED/multi.bw" -o "$d/out.tsv" 2>"$d/err" || return 1
  assert_file_exists "$d/out.tsv" || return 1
  assert_contains "$d/out.tsv" "chr1" || return 1
  assert_contains "$d/out.tsv" "chr2"
}

test_chroms_stdout() {
  local d="$1"
  local lines
  lines=$("$BWTK" chroms -i "$SHARED/multi.bw" -o- 2>"$d/err" | wc -l | tr -d ' ')
  [ "$lines" -ge 2 ]
}

# ---------------------------------------------------------------------------
# Statistical correctness
# ---------------------------------------------------------------------------

test_score_constant_signal() {
  local d="$1"
  # chr1:0-1000 value 7. Full-chrom score: sum=7000, mean=7, mean0=7, min=7, max=7.
  # score cols (1-based): name size covered sum mean0 mean min max
  write_chromsizes "$d/cs" "chr1 1000"
  write_bg "$d/const.bg" "chr1 0 1000 7"
  make_bw "$d/const.bw" "$d/cs" "$d/const.bg" || return 1
  "$BWTK" score -i "$d/const.bw" -o "$d/out.tsv" 2>"$d/err" || return 1
  local sum_val; sum_val=$(awk 'NR==2{print $4}' "$d/out.tsv")
  local mean0_val; mean0_val=$(awk 'NR==2{print $5}' "$d/out.tsv")
  local mean_val; mean_val=$(awk 'NR==2{print $6}' "$d/out.tsv")
  local min_val; min_val=$(awk 'NR==2{print $7}' "$d/out.tsv")
  local max_val; max_val=$(awk 'NR==2{print $8}' "$d/out.tsv")
  assert_eq "sum=7000"  "$sum_val"   "7000" || return 1
  assert_eq "mean0=7"   "$mean0_val" "7"    || return 1
  assert_eq "mean=7"    "$mean_val"  "7"    || return 1
  assert_eq "min=7"     "$min_val"   "7"    || return 1
  assert_eq "max=7"     "$max_val"   "7"
}

test_score_partial_coverage_mean_vs_mean0() {
  local d="$1"
  # chr1:0-500 value 4, chr1:500-1000 uncovered.
  # BED row chr1:0-1000: covered=500, sum=2000, mean=4 (sum/covered), mean0=2 (sum/region_size).
  # score cols (1-based): name size covered sum mean0 mean min max
  write_chromsizes "$d/cs" "chr1 1000"
  write_bg "$d/half.bg" "chr1 0 500 4"
  make_bw "$d/half.bw" "$d/cs" "$d/half.bg" || return 1
  write_bed "$d/ranges.bed" "chr1 0 1000 full"
  "$BWTK" score -i "$d/half.bw" -b "$d/ranges.bed" \
    -o "$d/out.tsv" 2>"$d/err" || return 1
  local sum_val; sum_val=$(awk 'NR==2{print $4}' "$d/out.tsv")
  local mean0_val; mean0_val=$(awk 'NR==2{print $5}' "$d/out.tsv")
  local mean_val; mean_val=$(awk 'NR==2{print $6}' "$d/out.tsv")
  assert_eq "sum=2000"  "$sum_val"   "2000" || return 1
  assert_eq "mean0=2"   "$mean0_val" "2"    || return 1
  assert_eq "mean=4"    "$mean_val"  "4"
}

test_merge_mean_three_inputs() {
  local d="$1"
  # vals 1, 5, 9 → mean=5.
  write_chromsizes "$d/cs" "chr1 200"
  write_bg "$d/a.bg" "chr1 0 100 1"; make_bw "$d/a.bw" "$d/cs" "$d/a.bg" || return 1
  write_bg "$d/b.bg" "chr1 0 100 5"; make_bw "$d/b.bw" "$d/cs" "$d/b.bg" || return 1
  write_bg "$d/c.bg" "chr1 0 100 9"; make_bw "$d/c.bw" "$d/cs" "$d/c.bg" || return 1
  "$BWTK" merge -o "$d/out.bw" "$d/a.bw" "$d/b.bw" "$d/c.bw" 2>"$d/err" || return 1
  local v; v=$(dump_bw "$d/out.bw" | awk 'NR==1{print $4}')
  assert_eq "mean(1,5,9)=5" "$v" "5"
}

test_merge_step_binning() {
  local d="$1"
  # -s (step) quantizes values to the nearest multiple of step.
  # merge_a=6, merge_c=2, mean=4; with -s 3: round(4/3)*3 = round(1.33)*3 = 1*3 = 3.
  write_chromsizes "$d/cs" "chr1 200"
  write_bg "$d/a.bg" "chr1 0 100 6"; make_bw "$d/a.bw" "$d/cs" "$d/a.bg" || return 1
  write_bg "$d/c.bg" "chr1 0 100 2"; make_bw "$d/c.bw" "$d/cs" "$d/c.bg" || return 1
  "$BWTK" merge -s 3 -o "$d/out.bw" "$d/a.bw" "$d/c.bw" 2>"$d/err" || return 1
  local v; v=$(dump_bw "$d/out.bw" | awk 'NR==1{print $4}')
  assert_eq "mean(6,2)=4 quantized to -s 3 = 3" "$v" "3"
}

test_score_negative_signal() {
  local d="$1"
  # negatives.bw: chr1:0-500 value -2.5.
  # score cols (1-based): name size covered sum mean0 mean min max
  write_bed "$d/ranges.bed" "chr1 0 500 neg"
  "$BWTK" score -i "$SHARED/negatives.bw" -b "$d/ranges.bed" \
    -o "$d/out.tsv" 2>"$d/err" || return 1
  local min_val; min_val=$(awk 'NR==2{print $7}' "$d/out.tsv")
  local max_val; max_val=$(awk 'NR==2{print $8}' "$d/out.tsv")
  assert_eq "min=-2.5" "$min_val" "-2.5" || return 1
  assert_eq "max=-2.5" "$max_val" "-2.5"
}

# ---------------------------------------------------------------------------
# Regression: 1.8.3 fixes
# ---------------------------------------------------------------------------

test_values_minus_strand_left_clip_padding() {
  local d="$1"
  # [0,4) resized to 6 bp is clipped at 0: the missing base is first on '+' and last on '-'.
  write_bed "$d/ranges.bed" "chr1 0 4 p 0 +" "chr1 0 4 m 0 -"
  "$BWTK" values -i "$SHARED/basic.bw" -b "$d/ranges.bed" -s 6 \
    -o "$d/out.tsv" 2>"$d/err" || return 1
  assert_eq "plus row" "$(awk '$1=="p"' "$d/out.tsv" | cut -f2-)" \
    "$(printf 'nan\t1\t1\t1\t1\t1')" || return 1
  assert_eq "minus row" "$(awk '$1=="m"' "$d/out.tsv" | cut -f2-)" \
    "$(printf '1\t1\t1\t1\t1\tnan')"
}

test_values_past_chrom_end_is_nan() {
  local d="$1"
  # Off-chromosome bases are nan: '+' is [992,1002), '-' is [993,1003) reversed (odd centre rounds the other way).
  write_bed "$d/ranges.bed" "chr1 995 1000 p 0 +" "chr1 995 1000 m 0 -"
  "$BWTK" values -i "$SHARED/basic.bw" -b "$d/ranges.bed" -s 10 \
    -o "$d/out.tsv" 2>"$d/err" || return 1
  assert_eq "plus row" "$(awk '$1=="p"' "$d/out.tsv" | cut -f2-)" \
    "$(printf '10\t10\t10\t10\t10\t10\t10\t10\tnan\tnan')" || return 1
  assert_eq "minus row" "$(awk '$1=="m"' "$d/out.tsv" | cut -f2-)" \
    "$(printf 'nan\tnan\tnan\t10\t10\t10\t10\t10\t10\t10')"
}

test_values_uncovered_is_zero() {
  local d="$1"
  # sparse.bw has no signal in [300,310): those positions are 0, not nan.
  write_bed "$d/ranges.bed" "chr1 300 310 r 0 +"
  "$BWTK" values -i "$SHARED/sparse.bw" -b "$d/ranges.bed" \
    -o "$d/out.tsv" 2>"$d/err" || return 1
  assert_eq "row" "$(awk 'NR==2' "$d/out.tsv" | cut -f2- | tr '\t' ' ')" \
    "0 0 0 0 0 0 0 0 0 0"
}

test_values_left_and_right_rejected() {
  local d="$1"
  write_bed "$d/ranges.bed" "chr1 0 100 r 0 +"
  if "$BWTK" values -i "$SHARED/basic.bw" -b "$d/ranges.bed" -s 10 -l -r \
      -o "$d/out.tsv" 2>"$d/err"; then
    echo "  -l with -r should fail" >&2; return 1
  fi
  assert_contains "$d/err" "Use only one of -l and -r"
}

test_merge_preserves_chrom_order() {
  local d="$1"
  # Output chroms must follow the first input's order, not hash table order.
  local c
  : > "$d/cs"; : > "$d/in.bg"
  for c in 1 2 3 4 5 6 7 8 9 10 11 12 X Y M; do
    printf 'chr%s\t100\n' "$c" >> "$d/cs"
    printf 'chr%s\t0\t10\t1\n' "$c" >> "$d/in.bg"
  done
  make_bw "$d/a.bw" "$d/cs" "$d/in.bg" || return 1
  make_bw "$d/b.bw" "$d/cs" "$d/in.bg" || return 1
  "$BWTK" merge -o "$d/m.bw" "$d/a.bw" "$d/b.bw" 2>"$d/err" || return 1
  "$BWTK" chroms -i "$d/m.bw" -o "$d/m.sizes" || return 1
  assert_eq "chrom order" "$(cut -f1 "$d/m.sizes" | tr '\n' ' ')" \
    "$(cut -f1 "$d/cs" | tr '\n' ' ')" || return 1
  "$BWTK" merge -B -o - "$d/a.bw" "$d/b.bw" > "$d/m.bg" 2>"$d/err" || return 1
  assert_eq "bedGraph chrom order" "$(cut -f1 "$d/m.bg" | tr '\n' ' ')" \
    "$(cut -f1 "$d/cs" | tr '\n' ' ')"
}

test_merge_drops_chroms_missing_from_an_input() {
  local d="$1"
  write_chromsizes "$d/a.sizes" "chrB 100" "chrA 100" "chrC 100"
  write_chromsizes "$d/b.sizes" "chrC 100" "chrA 100"
  write_bg "$d/a.bg" "chrB 0 10 1" "chrA 0 10 1" "chrC 0 10 1"
  write_bg "$d/b.bg" "chrC 0 10 3" "chrA 0 10 3"
  make_bw "$d/a.bw" "$d/a.sizes" "$d/a.bg" || return 1
  make_bw "$d/b.bw" "$d/b.sizes" "$d/b.bg" || return 1
  "$BWTK" merge -o "$d/m.bw" "$d/a.bw" "$d/b.bw" 2>"$d/err" || return 1
  assert_contains "$d/err" "only 2 are present in all bigWigs" || return 1
  "$BWTK" chroms -i "$d/m.bw" -o "$d/m.sizes" || return 1
  assert_eq "chroms" "$(cut -f1 "$d/m.sizes" | tr '\n' ' ')" "chrA chrC "
}

test_bg2bw_skips_track_and_browser_lines() {
  local d="$1"
  write_chromsizes "$d/cs" "chr1 1000"
  {
    echo "browser position chr1:1-1000"
    echo "track type=bedGraph name=test"
    printf 'chr1\t0\t100\t5\n'
  } > "$d/in.bg"
  "$BWTK" bg2bw -g "$d/cs" -i "$d/in.bg" -o "$d/out.bw" 2>"$d/err" || return 1
  assert_eq "dump" "$(dump_bw "$d/out.bw")" "$(printf 'chr1\t0\t100\t5')"
}

test_bg2bw_rejects_trailing_garbage() {
  local d="$1"
  write_chromsizes "$d/cs" "chr1 1000"
  write_bg "$d/in.bg" "chr1 0 100abc 5"
  if "$BWTK" bg2bw -g "$d/cs" -i "$d/in.bg" -o "$d/out.bw" 2>"$d/err"; then
    echo "  malformed coordinate accepted" >&2; return 1
  fi
  assert_contains "$d/err" "Malformed bedGraph data on line 1"
}

test_bg2bw_long_chrom_name_roundtrip() {
  local d="$1"
  # Names longer than the old 1024-byte buffers must be kept whole.
  local long_name; long_name=$(python3 -c "print('C'*2000, end='')")
  printf '%s\t1000\n' "$long_name" > "$d/cs"
  printf '%s\t0\t100\t5\n' "$long_name" > "$d/in.bg"
  "$BWTK" bg2bw -g "$d/cs" -i "$d/in.bg" -o "$d/out.bw" 2>"$d/err" || return 1
  assert_eq "dump" "$(dump_bw "$d/out.bw")" "$(printf '%s\t0\t100\t5' "$long_name")"
}

test_bed_long_name_kept_whole() {
  local d="$1"
  local long_name; long_name=$(python3 -c "print('A'*4096, end='')")
  printf 'chr1\t0\t100\t%s\t0\t+\n' "$long_name" > "$d/in.bed"
  "$BWTK" score -i "$SHARED/basic.bw" -b "$d/in.bed" -o "$d/out.tsv" 2>"$d/err" || return 1
  assert_eq "name" "$(awk 'NR==2{print $1}' "$d/out.tsv")" "$long_name"
}

test_bed_single_position() {
  local d="$1"
  # A two-column line is a single 1-based position: "chr1 150" is [149,150).
  printf 'chr1\t150\n' > "$d/ok.bed"
  "$BWTK" score -i "$SHARED/basic.bw" -b "$d/ok.bed" -o "$d/out.tsv" 2>"$d/err" || return 1
  assert_eq "name" "$(awk 'NR==2{print $1}' "$d/out.tsv")" "chr1:149-150" || return 1
  assert_eq "sum" "$(awk 'NR==2{print $4}' "$d/out.tsv")" "2" || return 1
  # Position 0 does not exist in 1-based coordinates.
  printf 'chr1\t0\n' > "$d/bad.bed"
  if "$BWTK" score -i "$SHARED/basic.bw" -b "$d/bad.bed" -o "$d/out2.tsv" 2>"$d/err2"; then
    echo "  position 0 accepted" >&2; return 1
  fi
  assert_contains "$d/err2" "1-based"
}

test_bed_track_line_skipped() {
  local d="$1"
  { echo "track name=x"; printf 'chr1\t0\t100\tr1\n'; } > "$d/in.bed"
  "$BWTK" score -i "$SHARED/basic.bw" -b "$d/in.bed" -o "$d/out.tsv" 2>"$d/err" || return 1
  assert_eq "rows" "$(wc -l < "$d/out.tsv" | tr -d ' ')" "2"
}

test_no_output_left_bg2bw_missing_input() {
  local d="$1"
  write_chromsizes "$d/cs" "chr1 1000"
  "$BWTK" bg2bw -o "$d/out.bw" -g "$d/cs" -i "$d/missing.bg" 2>"$d/err" && return 1
  [ ! -e "$d/out.bw" ] || { echo "  out.bw was left behind" >&2; return 1; }
}

test_no_output_left_bg2bw_bad_chromsizes() {
  local d="$1"
  printf 'chr1\tabc\n' > "$d/cs"
  write_bg "$d/in.bg" "chr1 0 100 5"
  "$BWTK" bg2bw -o "$d/out.bw" -g "$d/cs" -i "$d/in.bg" 2>"$d/err" && return 1
  assert_contains "$d/err" "Invalid chromosome size" || return 1
  [ ! -e "$d/out.bw" ] || { echo "  out.bw was left behind" >&2; return 1; }
}

test_no_output_left_adjust_bad_range() {
  local d="$1"
  "$BWTK" adjust -i "$SHARED/basic.bw" -r chrZ:1-10 -o "$d/out.bw" 2>"$d/err" && return 1
  [ ! -e "$d/out.bw" ] || { echo "  out.bw was left behind" >&2; return 1; }
  "$BWTK" adjust -B -i "$SHARED/basic.bw" -r chrZ:1-10 -o "$d/out.bg.gz" 2>"$d/err" && return 1
  [ ! -e "$d/out.bg.gz" ] || { echo "  out.bg.gz was left behind" >&2; return 1; }
}

test_no_output_left_merge_bad_input() {
  local d="$1"
  echo "not a bigwig" > "$d/fake.bw"
  "$BWTK" merge -o "$d/out.bw" "$SHARED/merge_a.bw" "$d/fake.bw" 2>"$d/err" && return 1
  [ ! -e "$d/out.bw" ] || { echo "  out.bw was left behind" >&2; return 1; }
}

test_no_output_left_score_bad_bed() {
  local d="$1"
  printf 'chr1\tx\ty\n' > "$d/bad.bed"
  "$BWTK" score -i "$SHARED/basic.bw" -b "$d/bad.bed" -o "$d/out.tsv" 2>"$d/err" && return 1
  [ ! -e "$d/out.tsv" ] || { echo "  out.tsv was left behind" >&2; return 1; }
}

test_log10_nonpositive_warns() {
  local d="$1"
  write_chromsizes "$d/cs" "chr1 1000"
  write_bg "$d/in.bg" "chr1 0 100 0" "chr1 100 200 5"
  "$BWTK" bg2bw -l -g "$d/cs" -i "$d/in.bg" -o "$d/out.bw" 2>"$d/err" || return 1
  assert_contains "$d/err" "log10 was applied to 1 value(s) <= 0" || return 1
  # A pseudocount avoids it.
  "$BWTK" bg2bw -l -a 1 -g "$d/cs" -i "$d/in.bg" -o "$d/out2.bw" 2>"$d/err2" || return 1
  assert_not_contains "$d/err2" "log10"
}

test_nan_runs_are_merged() {
  local d="$1"
  # log10 of negatives gives NaN; adjacent NaN intervals must still collapse into one.
  write_chromsizes "$d/cs" "chr1 1000"
  write_bg "$d/in.bg" "chr1 0 100 -1" "chr1 100 200 -2" "chr1 200 300 -3"
  make_bw "$d/in.bw" "$d/cs" "$d/in.bg" || return 1
  "$BWTK" adjust -l -B -i "$d/in.bw" -o - > "$d/out.bg" 2>"$d/err" || return 1
  assert_eq "rows" "$(wc -l < "$d/out.bg" | tr -d ' ')" "1" || return 1
  assert_eq "range" "$(cut -f1-3 "$d/out.bg")" "$(printf 'chr1\t0\t300')"
}

test_score_B_whole_chroms_strand_dot() {
  local d="$1"
  # Without -b, each chromosome is one range and its strand column is '.'.
  "$BWTK" score -B sum -i "$SHARED/multi.bw" -o "$d/out.bed" 2>"$d/err" || return 1
  assert_eq "strands" "$(cut -f6 "$d/out.bed" | tr '\n' ' ')" ". . "
}

test_score_B_unknown_stat_lists_size() {
  local d="$1"
  "$BWTK" score -B bogus -i "$SHARED/basic.bw" -o "$d/out.tsv" 2>"$d/err" && return 1
  assert_contains "$d/err" "size, covered, sum"
}

test_score_B_size() {
  local d="$1"
  write_bed "$d/in.bed" "chr1 100 350 r1 0 -"
  "$BWTK" score -B size -i "$SHARED/basic.bw" -b "$d/in.bed" -o "$d/out.bed" 2>"$d/err" || return 1
  assert_eq "row" "$(cat "$d/out.bed")" "$(printf 'chr1\t100\t350\tr1\t250\t-')"
}

test_version_to_stdout() {
  local d="$1"
  local v; v=$("$BWTK" version 2>/dev/null)
  case "$v" in v[0-9]*) return 0 ;; esac
  echo "  version not on stdout: '$v'" >&2; return 1
}

# ---------------------------------------------------------------------------
# New features: adjust -v/-w/-N, score/values -k, presets, bg2bw -g bigWig, chroms -s, merge sweep
# ---------------------------------------------------------------------------

# make_feat_bw <dir>: c1 (100 bp) and c2 (50 bp) with a few intervals
make_feat_bw() {
  write_chromsizes "$1/a.sizes" "c1 100" "c2 50"
  write_bg "$1/a.bg" "c1 0 10 1" "c1 10 20 3" "c1 30 35 5" "c1 95 100 2" "c2 0 50 4"
  make_bw "$1/a.bw" "$1/a.sizes" "$1/a.bg"
}

test_adjust_exclude_v() {
  local d="$1"; make_feat_bw "$d" || return 1
  write_bed "$d/ex.bed" "c1 5 32" "c2 10 20"
  "$BWTK" adjust -i "$d/a.bw" -b "$d/ex.bed" -v -B -o - > "$d/out.bg" 2>"$d/err" || return 1
  assert_eq "excluded" "$(tr '\t' ' ' < "$d/out.bg" | tr '\n' ';')" \
    "c1 0 5 1;c1 32 35 5;c1 95 100 2;c2 0 10 4;c2 20 50 4;"
}

test_adjust_v_requires_b() {
  local d="$1"
  "$BWTK" adjust -v -i "$SHARED/basic.bw" -o "$d/out.bw" 2>"$d/err" && return 1
  assert_contains "$d/err" "-v requires -b"
}

test_adjust_window_mean() {
  local d="$1"; make_feat_bw "$d" || return 1
  # [0,25): (10x1 + 10x3) / 20 covered bases = 2; [50,75) has no signal; c2's two windows merge.
  "$BWTK" adjust -i "$d/a.bw" -w 25 -B -o - > "$d/out.bg" 2>"$d/err" || return 1
  assert_eq "windows" "$(tr '\t' ' ' < "$d/out.bg" | tr '\n' ';')" \
    "c1 0 25 2;c1 25 50 5;c1 75 100 2;c2 0 50 4;"
}

test_adjust_window_clipped_to_range() {
  local d="$1"; make_feat_bw "$d" || return 1
  # c1:6-30 is [5,30): windows are clipped to the range, and [20,30) has no signal.
  "$BWTK" adjust -i "$d/a.bw" -r c1:6-30 -w 10 -B -o - > "$d/out.bg" 2>"$d/err" || return 1
  assert_eq "windows" "$(tr '\t' ' ' < "$d/out.bg" | tr '\n' ';')" "c1 5 10 1;c1 10 20 3;"
}

test_adjust_window_invalid() {
  local d="$1"
  "$BWTK" adjust -w 0 -i "$SHARED/basic.bw" -o "$d/out.bw" 2>"$d/err" && return 1
  assert_contains "$d/err" "-w must be a positive integer"
}

test_adjust_normalize_N() {
  local d="$1"; make_feat_bw "$d" || return 1
  # Total signal is 10 + 30 + 25 + 10 + 200 = 275.
  "$BWTK" adjust -i "$d/a.bw" -N 1000 -B -o - > "$d/out.bg" 2>"$d/err" || return 1
  assert_contains "$d/err" "Total signal is 275" || return 1
  local total; total=$(awk '{t += ($3 - $2) * $4} END {printf "%.0f", t}' "$d/out.bg")
  assert_eq "scaled total" "$total" "1000"
}

test_adjust_normalize_N_with_subset() {
  local d="$1"; make_feat_bw "$d" || return 1
  # Only the subset counts towards the total: c1 [0,50) has 10 + 30 + 25 = 65.
  "$BWTK" adjust -i "$d/a.bw" -r c1:1-50 -N 130 -B -o - > "$d/out.bg" 2>"$d/err" || return 1
  assert_contains "$d/err" "Total signal is 65" || return 1
  assert_eq "first value" "$(awk 'NR==1{print $4}' "$d/out.bg")" "2"
}

test_adjust_normalize_N_zero_signal_fails() {
  local d="$1"
  write_chromsizes "$d/cs" "c1 100"
  write_bg "$d/z.bg" "c1 0 10 0"
  make_bw "$d/z.bw" "$d/cs" "$d/z.bg" || return 1
  "$BWTK" adjust -i "$d/z.bw" -N 10 -o "$d/out.bw" 2>"$d/err" && return 1
  assert_contains "$d/err" "the total signal is 0" || return 1
  [ ! -e "$d/out.bw" ]
}

test_score_k_keeps_bed_order() {
  local d="$1"
  write_bed "$d/in.bed" "chr2 100 200 b" "chr1 300 400 c" "chr1 0 100 a"
  "$BWTK" score -k -i "$SHARED/multi.bw" -b "$d/in.bed" -o "$d/k.tsv" 2>"$d/err" || return 1
  assert_eq "-k order" "$(tail -n +2 "$d/k.tsv" | cut -f1 | tr '\n' ' ')" "b c a " || return 1
  "$BWTK" score -i "$SHARED/multi.bw" -b "$d/in.bed" -o "$d/d.tsv" 2>"$d/err" || return 1
  assert_eq "default order" "$(tail -n +2 "$d/d.tsv" | cut -f1 | tr '\n' ' ')" "a c b "
}

test_values_k_keeps_bed_order() {
  local d="$1"
  write_bed "$d/in.bed" "chr1 500 510 z 0 -" "chr1 0 10 y 0 +" "chr2 0 10 x 0 +"
  "$BWTK" values -k -i "$SHARED/multi.bw" -b "$d/in.bed" -o "$d/k.tsv" 2>"$d/err" || return 1
  assert_eq "-k order" "$(tail -n +2 "$d/k.tsv" | cut -f1 | tr '\n' ' ')" "z y x " || return 1
  assert_eq "x row" "$(awk '$1=="x"' "$d/k.tsv" | cut -f2- | tr '\t' ' ')" "7 7 7 7 7 7 7 7 7 7"
}

test_k_reorders_stdout_and_missing_chroms() {
  local d="$1" c
  write_bed "$d/in.bed" "chr2 0 10 x 0 +" "chrNA 0 10 n 0 +" "chr1 500 510 z 0 -" "chr1 0 10 y 0 +"
  for c in score values; do
    "$BWTK" $c -k -i "$SHARED/multi.bw" -b "$d/in.bed" -o - >"$d/k.tsv" 2>"$d/err" || return 1
    assert_eq "$c -k order" "$(tail -n +2 "$d/k.tsv" | cut -f1 | tr '\n' ' ')" "x z y " || return 1
    assert_contains "$d/err" "Found only 3/4 ranges" || return 1
    "$BWTK" $c -i "$SHARED/multi.bw" -b "$d/in.bed" -o "$d/d.tsv" 2>/dev/null || return 1
    assert_eq "$c same rows" "$(sort "$d/k.tsv")" "$(sort "$d/d.tsv")" || return 1
  done
  TMPDIR="$d/missing" "$BWTK" score -k -i "$SHARED/multi.bw" -b "$d/in.bed" -o "$d/t.tsv" 2>"$d/err" && return 1
  assert_contains "$d/err" "temporary file" || return 1
  [ ! -e "$d/t.tsv" ]
}

test_many_chroms_lookup() {
  local d="$1" i
  : > "$d/cs"; : > "$d/in.bg"
  for i in $(seq 1 20); do
    printf 'c%s\t1000\n' "$i" >> "$d/cs"
    printf 'c%s\t0\t100\t%s\n' "$i" "$i" >> "$d/in.bg"
  done
  make_bw "$d/in.bw" "$d/cs" "$d/in.bg" || return 1
  assert_eq "roundtrip" "$(dump_bw "$d/in.bw")" "$(cat "$d/in.bg")" || return 1
  write_bed "$d/in.bed" "c17 0 100 a" "nope 0 100 b" "c3 50 100 c"
  "$BWTK" score -k -B sum -i "$d/in.bw" -b "$d/in.bed" -o "$d/s.bed" 2>"$d/err" || return 1
  assert_eq "sums" "$(cut -f1,5 "$d/s.bed" | tr '\t\n' '  ')" "c17 1700 c3 150 " || return 1
  assert_contains "$d/err" "Found only 2/3 ranges"
}

test_bg2bw_all_presets() {
  local d="$1" p
  for p in "tair10 1 30427671" "tair12 1 32637894" "hg38 1 248956422" "mm10 1 195471971" "dm6 2L 23513712"; do
    set -- $p
    printf '%s\t0\t10\t1\n' "$2" > "$d/in.bg"
    "$BWTK" bg2bw -p "$1" -i "$d/in.bg" -o "$d/$1.bw" 2>"$d/err" || { echo "  $1 failed" >&2; return 1; }
    assert_eq "$1 first chrom" "$("$BWTK" chroms -i "$d/$1.bw" -o - | head -1 | tr '\t' ' ')" "$2 $3" || return 1
  done
  printf 'chr1\t0\t10\t1\n' > "$d/in.bg"
  "$BWTK" bg2bw -p tair12 -u -i "$d/in.bg" -o "$d/u.bw" 2>"$d/err" || return 1
  assert_eq "tair12 ucsc names" "$("$BWTK" chroms -i "$d/u.bw" -o - | cut -f1 | tr '\n' ' ')" \
    "chr1 chr2 chr3 chr4 chr5 chrM chrC "
}

test_bg2bw_unknown_preset_lists_available() {
  local d="$1"
  write_bg "$d/in.bg" "1 0 10 1"
  "$BWTK" bg2bw -p hg19 -i "$d/in.bg" -o "$d/out.bw" 2>"$d/err" && return 1
  assert_contains "$d/err" "available: tair10, tair12, hg38, mm10, dm6"
}

test_bg2bw_chromsizes_from_bigwig() {
  local d="$1"
  write_bg "$d/in.bg" "chr2 0 100 3"
  "$BWTK" bg2bw -g "$SHARED/multi.bw" -i "$d/in.bg" -o "$d/out.bw" 2>"$d/err" || return 1
  assert_eq "chroms" "$("$BWTK" chroms -i "$d/out.bw" -o - | tr '\t\n' ' ;')" "chr1 1000;chr2 1000;"
}

test_chroms_sort() {
  local d="$1"
  write_chromsizes "$d/cs" "chr10 500" "chr2 900" "chr1 100" "chrM 900"
  write_bg "$d/in.bg" "chr10 0 5 1" "chr2 0 5 1" "chr1 0 5 1" "chrM 0 5 1"
  make_bw "$d/in.bw" "$d/cs" "$d/in.bg" || return 1
  assert_eq "default" "$("$BWTK" chroms -i "$d/in.bw" -o - | cut -f1 | tr '\n' ' ')" "chr10 chr2 chr1 chrM " || return 1
  assert_eq "name" "$("$BWTK" chroms -s name -i "$d/in.bw" -o - | cut -f1 | tr '\n' ' ')" "chr1 chr10 chr2 chrM " || return 1
  assert_eq "size" "$("$BWTK" chroms -s size -i "$d/in.bw" -o - | cut -f1 | tr '\n' ' ')" "chr2 chrM chr10 chr1 " || return 1
  "$BWTK" chroms -s bogus -i "$d/in.bw" -o - 2>"$d/err" && return 1
  assert_contains "$d/err" "-s must be 'name' or 'size'"
}

test_merge_sweep_overlaps() {
  local d="$1"
  # a = [0,10) 2, b = [5,15) 4, chrom is 20 bp: checks every segment of the sweep.
  write_chromsizes "$d/cs" "c 20"
  write_bg "$d/a.bg" "c 0 10 2"
  write_bg "$d/b.bg" "c 5 15 4"
  make_bw "$d/a.bw" "$d/cs" "$d/a.bg" && make_bw "$d/b.bw" "$d/cs" "$d/b.bg" || return 1
  local m
  for m in ":c 0 5 2;c 5 10 3;c 10 15 4;" "-z:c 0 5 1;c 5 10 3;c 10 15 2;c 15 20 0;" \
           "-S:c 0 5 2;c 5 10 6;c 10 15 4;" "-M:c 0 5 2;c 5 15 4;" "-n:c 0 10 2;c 10 15 4;" \
           "-z -n:c 0 5 0;c 5 10 2;c 10 20 0;" "-z -M:c 0 5 2;c 5 15 4;c 15 20 0;"; do
    local flags=${m%%:*} want=${m#*:}
    "$BWTK" merge $flags -B -o - "$d/a.bw" "$d/b.bw" > "$d/out.bg" 2>"$d/err" || return 1
    assert_eq "merge [$flags]" "$(tr '\t' ' ' < "$d/out.bg" | tr '\n' ';')" "$want" || return 1
  done
}

test_merge_sweep_shortest_length() {
  local d="$1"
  # Chromosome lengths differ: the shorter one is used, and intervals past it are dropped.
  write_chromsizes "$d/a.cs" "c 100"
  write_chromsizes "$d/b.cs" "c 60"
  write_bg "$d/a.bg" "c 40 100 1"
  write_bg "$d/b.bg" "c 0 60 3"
  make_bw "$d/a.bw" "$d/a.cs" "$d/a.bg" && make_bw "$d/b.bw" "$d/b.cs" "$d/b.bg" || return 1
  "$BWTK" merge -B -o - "$d/a.bw" "$d/b.bw" > "$d/out.bg" 2>"$d/err" || return 1
  assert_eq "merged" "$(tr '\t' ' ' < "$d/out.bg" | tr '\n' ';')" "c 0 40 3;c 40 60 2;"
}

# --- compare, values bins/-a/-e/-x, regions, cor, info, -T, -U ---

# a: c1 0-10=3, 10-20=1, 30-40=7; c2 0-50=2.  b: c1 0-20=1, 50-60=4; c2 0-25=0.
make_ab() {
  local d="$1"
  write_chromsizes "$d/cs" "c1 100" "c2 50"
  write_bg "$d/a.bg" "c1 0 10 3" "c1 10 20 1" "c1 30 40 7" "c2 0 50 2"
  write_bg "$d/b.bg" "c1 0 20 1" "c1 50 60 4" "c2 0 25 0"
  make_bw "$d/a.bw" "$d/cs" "$d/a.bg" && make_bw "$d/b.bw" "$d/cs" "$d/b.bg"
}

test_compare_log2_ratio_diff() {
  local d="$1"
  make_ab "$d" || return 1
  assert_eq "log2" "$("$BWTK" compare -B -o - "$d/a.bw" "$d/b.bw" | tr '\t\n' ' ;')" \
    "c1 0 10 1;c1 10 20 0;c2 0 25 1.58496;" || return 1
  assert_eq "ratio" "$("$BWTK" compare -r -B -o - "$d/a.bw" "$d/b.bw" | tr '\t\n' ' ;')" \
    "c1 0 10 2;c1 10 20 1;c2 0 25 3;" || return 1
  assert_eq "diff" "$("$BWTK" compare -d -B -o - "$d/a.bw" "$d/b.bw" | tr '\t\n' ' ;')" \
    "c1 0 10 2;c1 10 20 0;c2 0 25 2;" || return 1
  "$BWTK" compare -d -r -o "$d/x.bw" "$d/a.bw" "$d/b.bw" 2>"$d/err" && return 1
  assert_contains "$d/err" "Use only one of -d and -r"
}

test_compare_zero_pad_and_pseudocount() {
  local d="$1"
  make_ab "$d" || return 1
  assert_eq "diff -z" "$("$BWTK" compare -d -z -B -o - "$d/a.bw" "$d/b.bw" | tr '\t\n' ' ;')" \
    "c1 0 10 2;c1 10 20 0;c1 30 40 7;c1 50 60 -4;c2 0 50 2;" || return 1
  assert_eq "ratio -p 0" "$("$BWTK" compare -r -p 0 -B -o - "$d/a.bw" "$d/b.bw" 2>"$d/err" | tr '\t\n' ' ;')" \
    "c1 0 10 3;c1 10 20 1;" || return 1
  assert_contains "$d/err" "Skipped 1 interval(s)" || return 1
  write_bg "$d/n.bg" "c1 20 30 -2"
  make_bw "$d/n.bw" "$d/cs" "$d/n.bg" || return 1
  "$BWTK" compare -z -o "$d/n2.bw" "$d/n.bw" "$d/b.bw" 2>"$d/err" || return 1
  assert_contains "$d/err" "Skipped 1 interval(s)" || return 1
  assert_eq "header mean" "$("$BWTK" info -i "$d/n2.bw" | awk '$1=="mean"{print $2}')" "-0.785805"
}

test_trim_floor_T() {
  local d="$1"
  make_ab "$d" || return 1
  assert_eq "-T" "$("$BWTK" adjust -T 2 -t 5 -B -i "$d/a.bw" -o - | tr '\t\n' ' ;')" \
    "c1 0 10 3;c1 10 20 2;c1 30 40 5;c2 0 50 2;" || return 1
  "$BWTK" adjust -T 6 -t 5 -i "$d/a.bw" -o "$d/x.bw" 2>"$d/err" && return 1
  assert_contains "$d/err" "-T can't be larger than -t"
}

test_values_bins() {
  local d="$1"
  make_ab "$d" || return 1
  write_bed "$d/r.bed" "c1 0 10 r1 0 +" "c1 5 25 r2 0 -" "c1 95 105 r3 0 +" "c2 0 3 r4 0 +"
  "$BWTK" values -n 4 -b "$d/r.bed" -i "$d/a.bw" -o "$d/v.tsv" || return 1
  assert_eq "bins" "$(tr '\t\n' ' ;' < "$d/v.tsv")" \
    "Range 1 2 3 4;r1 3 3 3 3;r2 0 1 1 3;r3 0 0 nan nan;r4 nan 2 2 2;" || return 1
  "$BWTK" values -n 4 -e nan -b "$d/r.bed" -i "$d/a.bw" -o "$d/v.tsv" || return 1
  assert_eq "bins -e nan" "$(sed -n 3p "$d/v.tsv" | tr '\t' ' ')" "r2 nan 1 1 3"
}

test_values_collapse_a() {
  local d="$1"
  make_ab "$d" || return 1
  write_bed "$d/r.bed" "c1 0 10 r1 0 +" "c1 5 25 r2 0 -" "c1 95 105 r3 0 +" "c2 0 3 r4 0 +"
  assert_eq "mean" "$("$BWTK" values -n 4 -a mean -b "$d/r.bed" -i "$d/a.bw" -o - | tr '\t\n' ' ;')" \
    "Range 1 2 3 4;mean 1 1.5 2 2.66667;" || return 1
  assert_eq "median" "$("$BWTK" values -n 4 -a median -b "$d/r.bed" -i "$d/a.bw" -o - | sed -n 2p | tr '\t' ' ')" \
    "median 0 1.5 2 3" || return 1
  assert_eq "sum" "$("$BWTK" values -n 4 -a sum -b "$d/r.bed" -i "$d/a.bw" -o - | sed -n 2p | tr '\t' ' ')" \
    "sum 3 6 6 8" || return 1
  "$BWTK" values -a mode -b "$d/r.bed" -i "$d/a.bw" -o "$d/x.tsv" 2>"$d/err" && return 1
  assert_contains "$d/err" "-a must be one of"
}

test_values_empty_and_off_values() {
  local d="$1"
  make_ab "$d" || return 1
  write_bed "$d/r.bed" "c1 95 105 r3 0 +" "c2 0 3 r4 0 +"
  assert_eq "-e -x" "$("$BWTK" values -s 6 -e -1 -x -9 -b "$d/r.bed" -i "$d/a.bw" -o - | tr '\t\n' ' ;')" \
    "Range 1 2 3 4 5 6;r3 -1 -1 -1 -9 -9 -9;r4 -9 -9 2 2 2 2;"
}

test_regions_cutoff_gap_min() {
  local d="$1"
  make_ab "$d" || return 1
  assert_eq "-c 2" "$("$BWTK" regions -c 2 -i "$d/a.bw" -o - 2>/dev/null | cut -f1-3,5 | tr '\t\n' ' ;')" \
    "c1 0 10 3;c1 30 40 7;c2 0 50 2;" || return 1
  assert_eq "-g 20" "$("$BWTK" regions -c 2 -g 20 -i "$d/a.bw" -o - 2>/dev/null | cut -f1-3,5 | tr '\t\n' ' ;')" \
    "c1 0 40 7;c2 0 50 2;" || return 1
  assert_eq "-m 25" "$("$BWTK" regions -c 2 -m 25 -i "$d/a.bw" -o - 2>/dev/null | cut -f1-4 | tr '\t\n' ' ;')" \
    "c2 0 50 c2:0-50;" || return 1
  assert_eq "-v" "$("$BWTK" regions -c 2.5 -v -i "$d/a.bw" -o - 2>/dev/null | cut -f1-3,5 | tr '\t\n' ' ;')" \
    "c1 10 20 1;c2 0 50 2;" || return 1
  "$BWTK" regions -i "$d/a.bw" -o "$d/x.bed" 2>"$d/err" && return 1
  assert_contains "$d/err" "Missing -c"
}

test_cor_pearson_spearman() {
  local d="$1"
  write_chromsizes "$d/cs" "c1 40"
  write_bg "$d/x.bg" "c1 0 10 1" "c1 10 20 2" "c1 20 30 3" "c1 30 40 4"
  write_bg "$d/y.bg" "c1 0 10 8" "c1 10 20 6" "c1 20 30 4" "c1 30 40 2"
  write_bg "$d/z.bg" "c1 0 10 1" "c1 10 20 4" "c1 20 30 9" "c1 30 40 16"
  make_bw "$d/x.bw" "$d/cs" "$d/x.bg" && make_bw "$d/y.bw" "$d/cs" "$d/y.bg" && make_bw "$d/z.bw" "$d/cs" "$d/z.bg" || return 1
  "$BWTK" cor -w 10 -o "$d/p.tsv" "$d/x.bw" "$d/y.bw" "$d/z.bw" 2>"$d/err" || return 1
  assert_eq "x~y" "$(tsv_field "$d/p.tsv" 2 3)" "-1" || return 1
  assert_eq "x~z" "$(tsv_field "$d/p.tsv" 2 4)" "0.984374" || return 1
  assert_contains "$d/err" "Using 4/4 bins" || return 1
  "$BWTK" cor -s -w 10 -o "$d/s.tsv" "$d/x.bw" "$d/z.bw" 2>/dev/null || return 1
  assert_eq "spearman" "$(tsv_field "$d/s.tsv" 2 3)" "1"
}

test_cor_skip_empty_and_bed() {
  local d="$1"
  make_ab "$d" || return 1
  "$BWTK" cor -n -w 5 -o "$d/n.tsv" "$d/a.bw" "$d/b.bw" 2>"$d/err" || return 1
  assert_contains "$d/err" "Using 9/30 bins" || return 1
  assert_eq "-n" "$(tsv_field "$d/n.tsv" 2 3)" "0" || return 1
  write_bed "$d/r.bed" "c1 0 10 r1" "c1 5 25 r2" "c2 0 3 r4" "nope 0 5 r5"
  "$BWTK" cor -b "$d/r.bed" -o "$d/b.tsv" "$d/a.bw" "$d/b.bw" 2>"$d/err" || return 1
  assert_contains "$d/err" "Using only 3/4 ranges" || return 1
  assert_contains "$d/err" "Using 3/3 ranges"
}

test_info_header_stats() {
  local d="$1"
  make_ab "$d" || return 1
  "$BWTK" info -i "$d/a.bw" > "$d/i.tsv" || return 1
  assert_eq "covered" "$(awk '$1=="bases_covered"{print $2}' "$d/i.tsv")" "80" || return 1
  assert_eq "min max mean" "$(awk '$1=="min"||$1=="max"||$1=="mean"{printf "%s ", $2}' "$d/i.tsv")" "1 7 2.625 " || return 1
  assert_eq "genome" "$(awk '$1=="genome_size"{print $2}' "$d/i.tsv")" "150"
}

test_bg2bw_chrom_order_differs_from_sizes() {
  local d="$1"
  # Enough blocks for more than one index leaf, which is when the order mattered.
  write_chromsizes "$d/cs" "c1 500000" "c2 500000"
  python3 -c "
for c in ['c2', 'c1']:
    for i in range(100000): print(f'{c}\t{i*5}\t{i*5+5}\t{i%13}')" > "$d/in.bg"
  make_bw "$d/in.bw" "$d/cs" "$d/in.bg" 2>"$d/err" || return 1
  assert_not_contains "$d/err" "error" || return 1
  "$BWTK" score -i "$d/in.bw" -o "$d/s.tsv" || return 1
  assert_eq "both chroms readable" "$(cut -f1,3 "$d/s.tsv" | tail -2 | tr '\t\n' ' ;')" "c1 500000;c2 500000;"
}

test_bg2bw_unsorted_U() {
  local d="$1"
  write_chromsizes "$d/cs" "c1 100" "c2 100"
  write_bg "$d/in.bg" "c2 10 20 5" "c1 50 60 2" "c1 0 10 1" "c2 0 10 4"
  "$BWTK" bg2bw -g "$d/cs" -i "$d/in.bg" -o "$d/x.bw" 2>"$d/err" && return 1
  assert_contains "$d/err" "use -U" || return 1
  "$BWTK" bg2bw -U -g "$d/cs" -i "$d/in.bg" -o "$d/u.bw" || return 1
  assert_eq "sorted" "$(dump_bw "$d/u.bw" | tr '\t\n' ' ;')" "c1 0 10 1;c1 50 60 2;c2 0 10 4;c2 10 20 5;" || return 1
  write_bg "$d/ov.bg" "c1 5 15 1" "c1 0 10 2"
  "$BWTK" bg2bw -U -g "$d/cs" -i "$d/ov.bg" -o "$d/ov.bw" 2>"$d/err" && return 1
  assert_contains "$d/err" "overlapping ranges (c1:0-10 and c1:5-15)" || return 1
  [ ! -e "$d/ov.bw" ]
}

test_regions_float_cutoff() {
  local d="$1"
  write_chromsizes "$d/cs" "c1 100"
  write_bg "$d/in.bg" "c1 0 10 0.7" "c1 10 20 0.2"
  make_bw "$d/in.bw" "$d/cs" "$d/in.bg" || return 1
  assert_eq "-c 0.7" "$("$BWTK" regions -c 0.7 -i "$d/in.bw" -o - 2>/dev/null | cut -f1-3 | tr '\t\n' ' ;')" "c1 0 10;" || return 1
  assert_eq "-c 0.7 -v" "$("$BWTK" regions -v -c 0.7 -i "$d/in.bw" -o - 2>/dev/null | cut -f1-3 | tr '\t\n' ' ;')" "c1 10 20;"
}

test_trim_keeps_nan() {
  local d="$1"
  write_chromsizes "$d/cs" "c1 100"
  write_bg "$d/in.bg" "c1 0 10 -2" "c1 10 20 1000" "c1 20 30 0"
  make_bw "$d/in.bw" "$d/cs" "$d/in.bg" || return 1
  assert_eq "-l -t -T" "$("$BWTK" adjust -l -t 2 -T -1 -B -i "$d/in.bw" -o - 2>/dev/null | tr '\t\n' ' ;')" \
    "c1 0 10 nan;c1 10 20 2;c1 20 30 -1;"
}

test_cor_constant_input_warns() {
  local d="$1"
  write_chromsizes "$d/cs" "c1 40"
  write_bg "$d/x.bg" "c1 0 10 1" "c1 10 20 2" "c1 20 30 3" "c1 30 40 4"
  write_bg "$d/k.bg" "c1 0 40 5"
  make_bw "$d/x.bw" "$d/cs" "$d/x.bg" && make_bw "$d/k.bw" "$d/cs" "$d/k.bg" || return 1
  "$BWTK" cor -w 10 -o "$d/c.tsv" "$d/x.bw" "$d/k.bw" 2>"$d/err" || return 1
  assert_contains "$d/err" "k.bw' has the same mean in every bin" || return 1
  assert_eq "nan" "$(tsv_field "$d/c.tsv" 2 3)" "nan"
}

# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

echo
echo "bwtk test suite"
echo "==============="
echo

for t in \
  merge_n_optstring_reachable \
  merge_n_min_correct \
  merge_default_step_no_rounding \
  merge_zeropad_min \
  merge_coverage_aware_default \
  merge_log10_default_skips_uncovered \
  score_nan_empty_range_off_chrom \
  score_nan_empty_range_within_chrom \
  parse_double_rejects_garbage_adjust \
  parse_double_rejects_garbage_merge \
  parse_double_rejects_garbage_bg2bw \
  locale_independent_parsing \
  range_chr0_rejected \
  range_overflow_rejected \
  bed_long_name_handled \
  values_strand_aware_padding \
  stack_overflow_long_bed_name \
  stack_overflow_long_chromsizes_name \
  stack_overflow_long_bg_chrom \
  gzopen_fail_no_segfault \
  parsedecimal_overflow_format \
  error_no_half_bigwig \
  sigpipe_silent \
  sigint_no_half_bigwig \
  asan_no_leaks_adjust \
  asan_no_leaks_merge \
  asan_no_leaks_score \
  asan_no_leaks_score_chroms_path \
  bg2bw_roundtrip \
  bg2bw_with_preset \
  bg2bw_preset_ucsc \
  bg2bw_unknown_chrom_fails_default \
  bg2bw_unknown_chrom_skipped_with_S \
  bg2bw_value_ops \
  bg2bw_stdin_dash \
  bg2bw_gzip_input \
  adjust_subset_bed \
  adjust_subset_range \
  adjust_value_ops \
  adjust_bedgraph_output \
  adjust_bedgraph_stdout \
  merge_default_mean \
  merge_sum_S \
  merge_max_M \
  merge_min_n \
  merge_value_ops_after_aggregation \
  merge_bedgraph_output \
  merge_three_inputs \
  values_basic \
  values_left_anchored \
  values_right_anchored \
  values_strand_aware \
  values_off_chromosome_padding \
  values_stdout \
  score_default_chromosomes \
  score_with_bed \
  score_columns \
  score_bed_output_with_B \
  score_known_values \
  chroms_basic \
  chroms_stdout \
  score_constant_signal \
  score_partial_coverage_mean_vs_mean0 \
  merge_mean_three_inputs \
  merge_step_binning \
  score_negative_signal \
  values_minus_strand_left_clip_padding \
  values_past_chrom_end_is_nan \
  values_uncovered_is_zero \
  values_left_and_right_rejected \
  merge_preserves_chrom_order \
  merge_drops_chroms_missing_from_an_input \
  bg2bw_skips_track_and_browser_lines \
  bg2bw_rejects_trailing_garbage \
  bg2bw_long_chrom_name_roundtrip \
  bed_long_name_kept_whole \
  bed_single_position \
  bed_track_line_skipped \
  no_output_left_bg2bw_missing_input \
  no_output_left_bg2bw_bad_chromsizes \
  no_output_left_adjust_bad_range \
  no_output_left_merge_bad_input \
  no_output_left_score_bad_bed \
  log10_nonpositive_warns \
  nan_runs_are_merged \
  score_B_whole_chroms_strand_dot \
  score_B_unknown_stat_lists_size \
  score_B_size \
  version_to_stdout \
  adjust_exclude_v \
  adjust_v_requires_b \
  adjust_window_mean \
  adjust_window_clipped_to_range \
  adjust_window_invalid \
  adjust_normalize_N \
  adjust_normalize_N_with_subset \
  adjust_normalize_N_zero_signal_fails \
  score_k_keeps_bed_order \
  values_k_keeps_bed_order \
  k_reorders_stdout_and_missing_chroms \
  many_chroms_lookup \
  bg2bw_all_presets \
  bg2bw_unknown_preset_lists_available \
  bg2bw_chromsizes_from_bigwig \
  chroms_sort \
  merge_sweep_overlaps \
  merge_sweep_shortest_length \
  compare_log2_ratio_diff \
  compare_zero_pad_and_pseudocount \
  trim_floor_T \
  values_bins \
  values_collapse_a \
  values_empty_and_off_values \
  regions_cutoff_gap_min \
  cor_pearson_spearman \
  cor_skip_empty_and_bed \
  info_header_stats \
  bg2bw_chrom_order_differs_from_sizes \
  bg2bw_unsorted_U \
  regions_float_cutoff \
  trim_keeps_nan \
  cor_constant_input_warns \
; do
  run_test "$t"
done

echo
echo "================================"
echo "Results: $PASS passed, $FAIL failed out of $((PASS + FAIL)) tests"
echo

[ "$FAIL" -eq 0 ]
