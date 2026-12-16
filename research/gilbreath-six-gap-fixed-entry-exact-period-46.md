# Fixed entering phase: the exact six-gap repair law has period 46

[Cauchy's exact cycle bound for the free phase](https://github.com/eliottcassidy2000/math/blob/4de22e2f2321097f0221a0422760f81a5eed9426/research/gilbreath-six-gap-shared-seams-sharp-four-per-twenty-three.md) reaches 4/23. What if the first vertex mod 5 is fixed in advance, as at a splice? Use the [normalized last-six-rows selector](https://github.com/eliottcassidy2000/math/blob/47e012a482db2e4112df4d988122afb53001d501/research/gilbreath-universal-119-gap-chunk-21-blocks.md) with this initial condition. At all N≥1 gaps the worst case over eligible words and nonzero entering residues has seam count at most

    floor((4N+30)/23).

The additive term 30 is sharp: equality in 23·seams−4N=30 holds at every N=50+46j, j≥0. The complete worst-case bill in this six-gap selector obeys B(N+46)=B(N)+8 for every N≥5 (B counts blocks, equal to seams + 1). This is a stricter model than free initial phase and is not a lower bound for repairs allowing longer blocks.

## Finite-state calculation with an exact tail certificate

Use the earlier selector's transition code, but keep every reachable normalized state as a vertex, instead of taking only a fixed-depth maximum. Store the increment in the newest normalized minimum as an edge weight c∈{0,1}. The eight seeds are all choices of first two ternary letters and entering mod-5 residue 1 or 2; simultaneous negation covers 3 and 4. They are at N=1 and each starts with one block. All are reachable in the named source problem. The resulting graph has **11028 states and 17840 edges**.

An edge has reweighted score w=23c−4, so a path starting with score 19 records 23B−4N. Compute a potential h by relaxing h(v)≥h(u)+w(u,v), starting at 19 on the eight seeds and −∞ elsewhere. This process stabilizes; the largest h is 53. Checking these inequalities proves the global bound and is independent of a length-only fit. To recover the exact length sequence, propagate the best score x(v) at length N. Discard any candidate x(v)<h(v)−23. This pruning is sound whenever we are seeking a score ≥30: the deficit h−x is nondecreasing under every edge, and h never exceeds 53. The complete pruned state vector repeats first as checked at lengths **184 and 230**, hence repeats from then on. At N=1 the score is 19 exactly; at N≥2 the computed maxima are always ≥30. The finite run plus the repeating vector therefore recovers the full exact bill.

Implementation details for replay with the earlier transition description:

    seeds = [...]
    h = [minus_infinity]*V
    for i in seeds: h[i] = 19
    while any relaxation improves h:
        h[v] = max(h[v],h[u]+23*c-4)  # each stored edge (u,v,c)
    assert max(h)==53
    x = [minus_infinity]*V
    for i in seeds: x[i] = 19
    reports = {}
    for N in range(1,231):
        reports[N] = (max(x),tuple(x))
        y = [minus_infinity]*V
        for u,v,c in edges:
            z = x[u]+23*c-4
            if z >= h[v]-23: y[v] = max(y[v],z)
        x = y
    assert reports[184][1] == reports[230][1]
    assert min(reports[N][0] for N in range(2,231)) >= 30
    assert all(reports[N][0] == reports[N+46][0] for N in range(5,185))

For exact independent checkpoints: the first four maxima are 19,38,34,30. The first period from N=5 is

    49 45 41 37 33 52 48 44 40 36 32 51 47 43 39 35 31 50 46 42 38 34 30
    49 45 41 37 33 52 48 44 40 36 32 51 47 43 39 35 31 50 46 42 38 34 53

One 50-gap witness reaching the bound from entering phase 1 is the 51-letter word:
121221121211212211212121212121221121221121211221211
It requires 11 blocks (10 seams), by the fixed-word four-residue dynamic program. The later witnesses follow from the exact length period, regardless of how many words attain it.

Carry the cuts from 5 to larger primes exactly as in the original six-gap proof. Fixing the entering residue at 5 does not fix the entering integer, absolute half-gap, or a terminal residue. This conclusion is an admissibility result on relaxed tapes, not a claim about consecutive prime realizations.
