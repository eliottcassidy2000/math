# Trace windows on a shared affine clock

**Status: PROVED** for exact compatibility and fiber counts, including ramified prime-power traces. The examples are **FINITE-EXACT**. The affine multiplier can be 3/4, but need not be. No independent laws, primality criterion, or new Lonely Runner inequality are claimed.

The [shared Fermat clock](riemann_fermat_mirror_shared_dyadic_clock_20261210.md) synchronized exact mirrors. Replace the narrow mirror condition by a trace window: under an affine action translated to multiplication by a unit a, retain T_i(t)=a^t+a^(-t) modulo each odd prime power q_i=p_i^h_i. This observable forgets the direction of time locally. What remains is one sign per nondegenerate trace and a graph of constraints among those signs, not a Cartesian product of arbitrary directions.

## 1. Reduce each trace fiber to two clock residues

At one modulus p^h assume the requested trace has a local representative x_0=a^r; otherwise it is already impossible. Put s=min(h,v_p(x_0-x_0^(-1))) and interpret zero as infinite valuation. The exact identity
`T(x)-T(x_0) = (x-x_0)(x-x_0^(-1))/x`
gives two cases.

- If h<=2s, having the same trace is precisely x=x_0 modulo p^ceil(h/2). To see necessity, if the first difference has valuation below ceil(h/2), it is below s, so both differences have that same valuation and their product has valuation below h. Sufficiency follows since both centers agree modulo p^ceil(h/2).
- If h>2s, the two centers are separated at depth s. At least one difference must have valuation greater than s, else their sum of valuations is too small. The other difference then has valuation exactly s. Thus the allowed x are the two disjoint balls x=x_0 or x_0^(-1) modulo p^(h-s).

Let k be ceil(h/2) in the first case and h-s in the second, and put D=ord_(p^k)(a). In both cases the trace condition is precisely t=±r mod D. In the first case the two clock residues coincide. This reduction retains the correct trace precision even when the roots collide modulo p; replacing the trace by an actual multiplier residue mod p^h would overcount constraints.

## 2. The signed compatibility graph

After the local reductions, put D_i for the reduced periods, r_i for the local witnesses, and g_ij=gcd(D_i,D_j). For each pair check r_i=r_j and r_i=-r_j modulo g_ij.

- If neither holds, the whole class is empty.
- If both hold, there is no edge.
- If exactly one holds, add an edge with the corresponding sign, prescribing the relative signs at i and j.

Vertices where 2r_i=0 mod D_i can be omitted from the graph after making the pair checks: they have no useful sign choice and cannot be incident to a forced edge. The other vertices, including isolated ones, are retained.

**The joint class exists iff no pair fails and every signed cycle has sign product +1.** Indeed after choosing local signs, generalized CRT asks only that all the chosen residues agree pairwise modulo g_ij. For each prime dividing the periods, a residue at a maximal exponent then supplies all lower exponents; ordinary CRT joins those primes. To solve the sign equations use one root sign per connected component and propagate along a spanning tree. Every omitted edge imposes its fundamental cycle equation. Changing a local witness r_i to -r_i merely switches the signs on its incident edges.

Let c be the number of connected components of the retained graph, L'=lcm_i D_i and L=lcm_i ord_(q_i)(a). If the test passes, exactly 2^c reduced sign assignments produce distinct times modulo L', since each retained vertex distinguishes its two residues. Each such time has L/L' lifts modulo L, so the exact mass in one full period is 2^c/L'. In particular the count is the number of *global time residues*, not the number of local representatives. The statement starts from local witnesses; it does not claim to find them cheaply.

## 3. A triangle with every two-window test passing

Set a=6889 and take the three prime moduli 31, 43, 71. The local values of a are (7,9,2), with orders (15,21,35). Prescribe trace residues (16,33,3), from local exponents (1,1,6). The pair gcds (3,5,7) give signs (+,+,-) for edges (12,13,23). So all pair projections hit, but there is no common time. In a period of length 105 the three separate pair counts are each 2 and the joint count is 0:

```python
from math import lcm
a, qs = 6889, [31, 43, 71]
ds = [next(t for t in range(1,q) if pow(a,t,q)==1) for q in qs]
assert ds == [15,21,35]
goals = [16,33,3]
rows = [[(pow(a,t,q)+pow(a,-t,q))%q == b
         for q,b in zip(qs,goals)] for t in range(lcm(*ds))]
assert [sum(x[i] and x[j] for x in rows)
        for i,j in [(0,1),(0,2),(1,2)]] == [2,2,2]
assert not any(all(x) for x in rows)
```

There is no fixed small-subset consistency test in the abstract clock model. To realize a signed cycle of any length >=3, assign a distinct odd prime to each edge, let each D_i be the product of the edge primes incident to i, and assign the residues r_i at both ends of each prime as 1 and the edge's declared sign. CRT constructs each r_i. Put one negative edge on the cycle: all proper vertex deletions pass, and the full system fails. This last construction concerns abstract exponent clocks; it does not assert that such cycles occur with every fixed multiplier or every specified family of moduli.

**Boundary.** The compression is special to one trace value per coordinate (a single reciprocal pair at an effective depth). Unions of trace values, interval windows, and arbitrary LRC clocks need not reduce to this graph. The next concrete question is which wider windows still admit bounded-size labels and a usable compatibility test.
