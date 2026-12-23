/* Independent checker: runs ALL 2^n zero-one inputs through a network file. Shares no code with the search.
 * usage: exhaustive n file     (file: layers like [(0,1),(2,3)], comparator (i,j), i<j, min goes to i)
 * Bit-parallel on 64-bit words: the low 6 input bits are fixed patterns, the rest come from a counter. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(int argc, char **argv) {
  int n = atoi(argv[1]), m = 0, a[2000], b[2000], ch;
  FILE *f = fopen(argv[2], "r");
  if (!f || n < 7 || n > 44) { puts("bad arguments"); return 2; }
  int num = -1, have = 0, first = 0;
  while ((ch = fgetc(f)) != EOF) {
    if (ch >= '0' && ch <= '9') { num = (num < 0 ? 0 : num) * 10 + ch - '0'; continue; }
    if (num >= 0) { if (!have) { first = num; have = 1; } else { a[m] = first; b[m] = num; m++; have = 0; } num = -1; }
  }
  fclose(f);
  if (have) { puts("odd number of endpoints"); return 2; }
  int when[64] = {0}, depth = 0;
  for (int c = 0; c < m; c++) {
    if (a[c] < 0 || a[c] >= b[c] || b[c] >= n) { printf("bad comparator %d,%d\n", a[c], b[c]); return 2; }
    int d = (when[a[c]] > when[b[c]] ? when[a[c]] : when[b[c]]) + 1;
    when[a[c]] = when[b[c]] = d; if (d > depth) depth = d;
  }
  static const uint64_t pat[6] = {0xAAAAAAAAAAAAAAAAull, 0xCCCCCCCCCCCCCCCCull, 0xF0F0F0F0F0F0F0F0ull,
                                  0xFF00FF00FF00FF00ull, 0xFFFF0000FFFF0000ull, 0xFFFFFFFF00000000ull};
  uint64_t blocks = 1ull << (n - 6), failed = 0, tested = 0;
  #pragma omp parallel for reduction(+:failed,tested) schedule(static)
  for (uint64_t h = 0; h < blocks; h++) {
    uint64_t w[64], bad = 0;
    for (int i = 0; i < 6; i++) w[i] = pat[i];
    for (int i = 6; i < n; i++) w[i] = 0 - ((h >> (i - 6)) & 1);
    for (int c = 0; c < m; c++) { uint64_t x = w[a[c]], y = w[b[c]]; w[a[c]] = x & y; w[b[c]] = x | y; }
    for (int i = 0; i + 1 < n; i++) bad |= w[i] & ~w[i + 1];
    failed += __builtin_popcountll(bad); tested += 64;
  }
  printf("%s: n=%d size=%d depth=%d tested=%llu failed=%llu %s\n", argv[2], n, m, depth,
         (unsigned long long)tested, (unsigned long long)failed, failed ? "NOT A SORTER" : "SORTS");
  return failed != 0;
}
