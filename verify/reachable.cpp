// vcheck n file : independent sorting-network verifier for up to 64 wires (shares no code with the search tools).
// Follows the set of reachable 0-1 vectors comparator by comparator: wires start as independent components {0,1};
// a comparator joining two components replaces them by their product. At the end every wire must lie in one
// component whose every vector is sorted. Prints size, ASAP depth, number of reachable outputs, verdict.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <fstream>
#include <string>
using namespace std;
typedef uint64_t u64;
int main(int argc, char** argv) {
  if (argc < 3) { puts("usage: vcheck n file"); return 2; }
  int n = atoi(argv[1]);
  if (n < 2 || n > 64) { puts("n out of range"); return 2; }
  ifstream in(argv[2]); string s, all; while (getline(in, s)) all += s + "\n";
  vector<pair<int,int>> cs; long num = -1; int first = -1;
  for (char ch : all) {
    if (ch >= '0' && ch <= '9') { num = (num < 0 ? 0 : num) * 10 + (ch - '0'); continue; }
    if (num >= 0) { if (first < 0) first = (int)num; else { cs.push_back({first, (int)num}); first = -1; } num = -1; }
  }
  if (first >= 0) { puts("odd number of endpoints"); return 2; }
  vector<int> dep(n, 0); int depth = 0;
  for (auto& c : cs) {
    if (c.first < 0 || c.first >= c.second || c.second >= n) { printf("bad comparator %d,%d\n", c.first, c.second); return 2; }
    int d = max(dep[c.first], dep[c.second]) + 1; dep[c.first] = dep[c.second] = d; depth = max(depth, d);
  }
  vector<int> comp(n); vector<vector<u64>> S(n);
  for (int i = 0; i < n; i++) { comp[i] = i; S[i] = {0, 1ull << i}; }
  const size_t CAP = 60000000;
  for (auto& c : cs) {
    int a = comp[c.first], b = comp[c.second];
    if (a != b) {
      if ((double)S[a].size() * S[b].size() > CAP) { printf("set too large (%zu x %zu)\n", S[a].size(), S[b].size()); return 3; }
      vector<u64> r; r.reserve(S[a].size() * S[b].size());
      for (u64 x : S[a]) for (u64 y : S[b]) r.push_back(x | y);
      S[a].swap(r); vector<u64>().swap(S[b]);
      for (int i = 0; i < n; i++) if (comp[i] == b) comp[i] = a;
    }
    u64 A = 1ull << c.first, B = 1ull << c.second;
    for (u64& x : S[a]) if ((x & A) && !(x & B)) x ^= A | B;
    sort(S[a].begin(), S[a].end()); S[a].erase(unique(S[a].begin(), S[a].end()), S[a].end());
  }
  int root = comp[0]; bool one = true; for (int i = 0; i < n; i++) one &= comp[i] == root;
  u64 full = n == 64 ? ~0ull : ((1ull << n) - 1); size_t bad = 0;
  if (one) for (u64 x : S[root]) { u64 z = full & ~x; if (z & (z + 1)) bad++; }
  printf("%s: n=%d size=%zu depth=%d reachable_outputs=%zu unsorted=%zu %s\n", argv[2], n, cs.size(), depth,
         one ? S[root].size() : (size_t)0, bad, (one && bad == 0) ? "SORTS" : "NOT A SORTER");
  return (one && bad == 0) ? 0 : 1;
}
