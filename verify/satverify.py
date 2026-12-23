"""satverify.py n file : asks a SAT solver for an input that the network leaves unsorted.
Plain Tseitin encoding of one copy of the network (min = AND, max = OR, both directions).
Needs the Kissat SAT solver on PATH or in $KISSAT. UNSAT means the network sorts every 0-1 input, hence every input. Prints SORTS or a counterexample."""
import sys, re, subprocess, os, tempfile
n = int(sys.argv[1]); f = sys.argv[2]
cs = [tuple(map(int, p)) for p in re.findall(r'\((\d+),(\d+)\)', open(f).read())]
assert all(0 <= a < b < n for a, b in cs), 'bad comparator'
nv = n; cur = list(range(1, n + 1)); cl = []
for a, b in cs:
    x, y = cur[a], cur[b]
    lo, hi = nv + 1, nv + 2; nv += 2
    cl += [[-lo, x], [-lo, y], [lo, -x, -y]]          # lo = x AND y
    cl += [[hi, -x], [hi, -y], [-hi, x, y]]           # hi = x OR y
    cur[a], cur[b] = lo, hi
# unsorted output: some position i holds 1 while position i+1 holds 0
sel = []
for i in range(n - 1):
    s = nv + 1; nv += 1; sel.append(s)
    cl += [[-s, cur[i]], [-s, -cur[i + 1]]]
cl.append(sel)
tmp = os.path.join(tempfile.gettempdir(), f'satverify_{os.getpid()}.cnf')
with open(tmp, 'w') as o:
    o.write(f'p cnf {nv} {len(cl)}\n' + ''.join(' '.join(map(str, c)) + ' 0\n' for c in cl))
p = subprocess.run([os.environ.get('KISSAT', 'kissat'), '-q', tmp], capture_output=True, text=True); os.remove(tmp)
st = [l for l in p.stdout.splitlines() if l.startswith('s ')][0].strip()
if st == 's UNSATISFIABLE':
    print(f'{f}: n={n} size={len(cs)} SORTS (no unsorted input exists)'); sys.exit(0)
m = set(int(x) for l in p.stdout.splitlines() if l.startswith('v ') for x in l[2:].split())
x = ''.join('1' if (w + 1) in m else '0' for w in range(n))
print(f'{f}: n={n} size={len(cs)} NOT A SORTER, counterexample input {x}'); sys.exit(1)
