"""Compile the finite support test, supplying an exact internal basis and six pair lists."""
import subprocess
import tempfile
from itertools import combinations, product
from pathlib import Path
from check_digits import action, adj, basis, ext, subgroup, I, J, M

triple = (0, 15, 51)
V = adj(triple)
assert len(list(basis(V, -8))) == 14
x, y, z = triple
yp = [I]
for k in range(6):
    yp.append(M[yp[-1]][y])
N = [I] + [M[M[g][x]][J[g]] for g in yp]
assert z == M[N[4]][yp[5]]
assert len(set(N)) == 8 and all(M[g][g] == I for g in N)
assert {M[g][h] for g in N for h in yp} == subgroup(triple)
chars = [[1] + [1 if (s+j)%7 in (0,1,3) else -1 for j in range(7)] for s in range(7)]
for chi in chars:
    assert all(chi[i]*chi[j] == chi[N.index(M[g][h])]
               for i,g in enumerate(N) for j,h in enumerate(N))

U = [1,0,0,1,-1,-1,0, -18,0,-1,1,-1,0,-1, 1,0,1,-18,0,-1,1, 9,0,0,9,9,9,0]
W = [0,1,4,-4,4,0,-4, 0,-4,4,-4,0,-4,0, 0,-4,0,1,4,4,-4, 0,0,35,35,35,0,-35]


def mode(s, L):
    v = [0]*224
    for i, k, j in product(range(4), range(7), range(8)):
        u = 56*i + action[M[N[j]][yp[k]]][0]
        v[u] = L[7*i+(k+s)%7] * chars[s][j] % 71
    assert all((8*v[i]+sum(v[j] for j in V[i]))%71 == 0 for i in range(224))
    return v


B = [mode(s,L) for s in range(7) for L in (U,W)]
Q = ((12,47),(47,50))
for i,v in enumerate(B):
    for j,w in enumerate(B):
        a = sum(v[k]*(8*w[k]+sum(w[u] for u in V[k])) for k in range(224))
        assert a%71 == 0 and a//71%71 == (Q[i%2][j%2] if i//2 == j//2 else 0)
assert all((12+94*x+50*x*x)%71 for x in range(71))

# Every support up to size four can be rotated into a four-set with index 0 active.
reps = [a for a in combinations(range(7),4)
        if a == min(tuple(sorted((x+d)%7 for x in a)) for d in range(7))]
for n in range(1,5):
    for S in combinations(range(7),n):
        assert any({(x-s)%7 for x in S} <= set(R) for s in S for R in reps)
print('Fano character basis, anisotropic blocks and support reduction passed', flush=True)
print('Four-set, projective vectors passing degree four, passing all three histograms', flush=True)
pairs = ext(V)
data = [list(row) for row in zip(*B)]
data += [list(row) for pair in pairs for P in pair for row in P]
data += [list(R) for R in reps]
raw = ''.join(' '.join(map(str,row))+'\n' for row in data)
with tempfile.TemporaryDirectory() as tmp:
    exe = str(Path(tmp)/'fano')
    source = str(Path(__file__).with_name('fano.cpp'))
    subprocess.run(['c++','-std=c++17','-O3',source,'-o',exe], check=True)
    subprocess.run([exe],input=raw,text=True,check=True)
