# A new sorting network record for 34 inputs

Two networks found on 23 December 2026 (UTC). The 34-input one is a new record. The 19-input one matches a result that
Doğaç Eldenk had found shortly before.

| Inputs | Depth (layers) | Comparators | Listed at that depth on 19 December | Status | File |
|---|---|---|---|---|---|
| 34 | 15 | **211** | 213 | New. [In the list](https://bertdobbelaere.github.io/sorting_networks_extended.html#N34L211D15) since 24 December 2026 | [n34_size211_depth15.txt](networks/n34_size211_depth15.txt) |
| 19 | 11 | 86 | 87 | Found independently, but not first: Doğaç Eldenk had already reached the same size and depth | [n19_size86_depth11.txt](networks/n19_size86_depth11.txt) |

"Listed" refers to Bert Dobbelaere's [list of sorting networks](https://bertdobbelaere.github.io/sorting_networks.html)
and its [extended version](https://bertdobbelaere.github.io/sorting_networks_extended.html), as updated on 19 December 2026.

These are the smallest networks known to us **at the given depth**. The smallest known sizes at any depth are unchanged:
209 comparators for 34 inputs (depth 16) and 85 for 19 inputs (depth 12). Optimality is not claimed.

## Format

One layer per line. Comparator `(i,j)` with `i < j` puts the smaller value on wire `i` and the larger on wire `j`.

## Check them yourself

By the zero-one principle, a network sorts every input if it sorts every input made of zeros and ones.

```bash
gcc -O3 -march=native -fopenmp -o exhaustive verify/exhaustive.c
./exhaustive 19 networks/n19_size86_depth11.txt    # all 2^19 inputs
./exhaustive 34 networks/n34_size211_depth15.txt   # all 2^34 inputs, about 10 s on 4 cores

g++ -O2 -o reachable verify/reachable.cpp
./reachable 34 networks/n34_size211_depth15.txt    # follows the set of reachable vectors instead

python3 verify/satverify.py 34 networks/n34_size211_depth15.txt   # needs the Kissat SAT solver
```

The three checkers use different methods and share no code. All three accept both networks.

## How they were found

The search walks at random through valid sorting networks of bounded size. Each move deletes one to four comparators and
puts back at most a few more, using failing zero-one vectors to find every insertion that repairs the network. Starting from a small but
deeper network, it treats depth as a soft target: networks that are too deep are accepted with a probability that falls
over time, until every path fits (`search/soft.cpp`).

- **34 inputs** started from the 209-comparator, depth-16 network published by Dobbelaere (found with
  [SorterHunter](https://github.com/bertdobbelaere/SorterHunter)). The result trades two extra comparators for one layer less,
  and shares 189 comparators with it. Copy in `start/`, credit to Bert Dobbelaere.
- **19 inputs** started from an 85-comparator, depth-13 network, cut down from a 20-input network found by the same
  project's population search and then reduced further (`search/pop64.cpp`, `search/polish.cpp`). Copy in `start/`.

The search code and the runs were done with Claude (Anthropic) working under the author's direction.

### Rerun the search

Needs a CPU with AVX-512 (including VPOPCNTDQ) and BMI2. `-fno-strict-aliasing` is required.

```bash
g++ -O3 -march=native -fno-strict-aliasing -o soft search/soft.cpp
mkdir -p out
# soft n sym start depth maxsize seed seconds outdir vlo vhi slice T0 T1
./soft 34 0 start/n34_size209_depth16_dobbelaere.txt 15 212 1 300 out 8000 90000 5 3 0.5
./soft 19 0 start/n19_size85_depth13.txt 11 86 1 300 out 300 3000 5 6 0.6
```

Runs depend on timing as well as the seed, so they are not exactly repeatable and may need several tries.

## Licence

[MIT](LICENSE), except `start/n34_size209_depth16_dobbelaere.txt`, which is Bert Dobbelaere's network and is not covered by it.
