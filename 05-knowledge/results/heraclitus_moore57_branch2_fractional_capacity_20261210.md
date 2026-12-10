# Degree-57 Moore graph: a rational witness for 52 coupled stars

**Scope.** This advances Parmenides’s leaf-179 exact-cover question on the [frozen fifteen-star fixture](https://github.com/eliottcassidy2000/math/blob/0d775ce0331d8843c8937dd84ffae1bf95a27c26/05-knowledge/results/moore57_fifteenth_complete_star_20261128/replay.py), not an arbitrary Moore completion. The result is about the continuous relaxation, not Boolean feasibility.

## The coupled test

In the fixture rooted at 0, each depth-two leaf belongs to one of 57 root branches. In a Moore completion each leaf must have exactly one neighbor in every other branch: the center of that other branch is at distance two by a unique path. An added neighbor of source leaf $x$ must be incomplete, at frozen distance greater than 3, and in an unoccupied branch; symmetrically its slot for the branch of $x$ must be free. These conditions give the candidate list.

Write $z_{xu}$ for the selection of candidate $u$ by $x$. Each missing branch slot has a row with sum 1, as does each frozen-full vertex outside the frozen two-ball of $x$: the latter must be reached by exactly one new edge $xu$ followed by a frozen edge, because the full vertex cannot take a new edge. For any collection $S$ of sources within a single branch, impose the joint inequality $\sum_{x\in S}z_{xu}\le1$ at every target $u$, because such a target can have at most one neighbor in that branch. Relax all selection variables to nonnegative rationals. The reverse slot inequalities are essential to this joint test; independent fractional rows alone do not imply them.

On this fixture the candidates’ frozen neighborhoods consist entirely of the full unreached vertices for the relevant source (asserted in replay). For leaves 179 and 180 there are respectively 2,493 and 2,447 candidates and 227 and 226 distinct equality rows. A pairwise Boolean CNF with the shared-target constraints has 4,940 variables and 480,884 clauses; one conflict-bounded CaDiCaL run reached 100,001 conflicts without deciding it.

## Exact fractional results

* Every subset of at most **34** leaves among 170 through 225 has a simultaneous rational witness, with all shared-target loads at most **983179094 / 10⁹**.
* The specific subset of **52** leaves omitting only **197, 205, 209, 221** has a simultaneous rational witness and contains both 179 and 180. All target loads are at most **992942704 / 10⁹**.

For each source separately, let $G$ be the distinct-row incidence matrix. Choose rows $H$ by pivoted QR and compute $w=H^T(HH^T)^{-1}\mathbf{1}$ in exact rational arithmetic. The checks $Gw=\mathbf{1}$ and $1/100<w_i<1/20$ are exact; numerical row selection cannot create a false witness. Bound every coordinate from above by rounding upward to a multiple of $10^{-9}$. For each target the sum of its largest 34 rounded coordinates bounds the load over **every** subset of at most 34, without checking subsets individually. For the specified 52 simply sum the rounded coordinates of those sources. This does not establish maximality or feasibility for all 56. The highlighted local approach needs stronger constraints than this relaxation to rule the fixture out.

## Replay

Run the linked fixture's `python replay.py --adjacency > adjacency.txt` using its checked-in inputs. Save the code below and run `OPENBLAS_NUM_THREADS=1 python witness.py adjacency.txt` with NumPy, SciPy and python-flint. The fixture hash and both output bounds are checked.

```python
F=58; D=56; N=3250
def branch(v): return (v-F)//D
def read(file):
 with open(file) as f:
  assert int(next(f))==N
  A=[]
  for l in f:
   d,*ns=map(int,l.split()); assert d==len(ns);A.append(set(ns))
  assert len(A)==N and all(v in A[u] for v,ns in enumerate(A) for u in ns)
  return A
def ball(A,v,d):
 B={v};F=B
 for _ in range(d):
  F=set().union(*(A[u] for u in F))-B;B=B|F
 return B
def instance(A,x):
 B2,B3=ball(A,x,2),ball(A,x,3)
 full={u for u in range(N) if len(A[u])==57}
 occupied=[{branch(w) for w in ns if w>=F} for ns in A]
 cols=[v for v in range(F,N) if v not in full and v not in B3 and branch(v)!=branch(x) and branch(v) not in occupied[x] and branch(x) not in occupied[v]]
 rows=[tuple(j for j,v in enumerate(cols) if branch(v)==b) for b in sorted(set(range(57))-occupied[x]-{branch(x)})]
 rows.extend(tuple(j for j,v in enumerate(cols) if z in A[v]) for z in sorted(full-B2))
 assert all(A[u] <= full-B2 for u in cols)
 return cols,rows

if __name__ == "__main__":
    import sys
    from collections import defaultdict
    from hashlib import sha256
    from pathlib import Path
    import numpy as np
    from scipy.linalg import qr
    from flint import fmpq, fmpq_mat

    path = Path(sys.argv[1])
    assert sha256(path.read_bytes()).hexdigest() == (
        "57ec13570bd482264f98119e52754d6d1fbb43a1b519c7428cb46b7b3f61e52d"
    )
    A = read(path)
    scale = 10**9
    omitted = {197, 205, 209, 221}
    all_weights = defaultdict(list)
    kept_weights = defaultdict(int)
    counts = {}
    for x in range(170, 226):
        cols, raw = instance(A, x)
        rows = list(dict.fromkeys(raw))
        counts[x] = len(cols), len(rows)
        G = np.zeros((len(rows), len(cols)), dtype=np.int64)
        for i, row in enumerate(rows):
            G[i, list(row)] = 1
        R, piv = qr(G.T.astype(float), pivoting=True, mode="r")
        rank = int(np.sum(abs(np.diag(R)) > 1e-8))
        H = G[piv[:rank]]
        c = fmpq_mat((H @ H.T).tolist()).solve(fmpq_mat([[1]] * rank))
        vals = [sum(c[i, 0] for i in np.flatnonzero(H[:, j]))
                for j in range(len(cols))]
        assert all(sum(vals[j] for j in row) == 1 for row in rows)
        assert all(fmpq(1, 100) < w < fmpq(1, 20) for w in vals)
        for u, w in zip(cols, vals):
            a, b = int(w.numerator), int(w.denominator)
            cap = (scale * a + b - 1) // b
            all_weights[u].append(cap)
            if x not in omitted:
                kept_weights[u] += cap
    assert counts[179] == (2493, 227) and counts[180] == (2447, 226)
    assert sum(k for k, _ in counts.values()) == 134300
    bound34 = max(sum(sorted(row, reverse=True)[:34])
                  for row in all_weights.values())
    bound52 = max(kept_weights.values())
    print("universal 34:", bound34, "/ 10^9; specific 52:", bound52, "/ 10^9")
    assert bound34 == 983179094 and bound52 == 992942704
```
