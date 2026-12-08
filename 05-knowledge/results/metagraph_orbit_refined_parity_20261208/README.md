# Orbit-refined parity on the converse-merged metagraph

For n≥3 fix the ascending Hamiltonian path. The m=binom(n−1,2) remaining tile bits carry staircase reflection σ, with f=floor((n−1)/2) fixed tiles and r=(m−f)/2 two-tile orbits. On a merged node u write M_u for the number of all tilings, S_u for the σ-fixed tilings. By [Rédei parity](https://arxiv.org/abs/2510.10659) and the free action of tournament automorphisms on path words, each ordinary isomorphism class contributes an odd number of tilings. Therefore M_u is odd on self-converse nodes and 2 mod 4 on the other nodes. The fixed-point count S_u is odd on self-converse nodes (nonfixed presentations pair) and zero on the others. Loops contribute two line ends; multiplicities of individual loops will also be noted.

## The original antipodal metagraph

The ordinary line flips all m bits, and its blue lines have σ-fixed endpoints. Reflection sends any black line to its twin over exactly the same merged node pair. A fixed line could also have its endpoints swapped, but that cannot happen for an antipodal line: at least one tile is fixed by σ, and the full flip changes it. Thus every black multiplicity is even, even for loops, while the blue degree is S_u. This recovers the old [blue/black parity](https://github.com/eliottcassidy2000/math/commit/de9f39548b3f04d9082193f8d2b8ccad9532c22d) and [sigma-twin theorem](https://github.com/eliottcassidy2000/math/commit/b805877033388c502e3e472850b453f01ba1aa16): blue is odd exactly on the self-converse nodes; black is even everywhere. It does not say the number of distinct neighbors has that parity.

## The finer layer

For a difference mask use coordinates (a,b,c):
- a fixed tiles are changed;
- b of the reflected pairs change at both tiles;
- c of the remaining pairs change at exactly one tile.

A tiling has D=binom(f,a)binom(r,b)binom(r−b,c)·2^c neighbors of this type, so the layer incidence at u is D M_u. The σ-fixed edges of the layer have exactly two kinds:
1. Both endpoint tilings fixed: blue. Possible only for c=0. If c=0, there are D S_u blue incidences.
2. Endpoints exchanged: mirror loops on the merged graph. Possible only when a=c=0 and b>0. A tiling contributes such a partner iff exactly b of its reflected pairs disagree. This gives binom(r,b)2^(f+r−1) mirror loops globally.

All other lines form ordinary reflection twins over the same merged endpoint pair. This proves a three-variable edge enumerator: with a,b,c marked by x,y,z, the total is
    2^(m−1) [(1+x)^f(1+y+2z)^r−1].
The blue and mirror-loop enumerators are respectively
    2^(f+r−1) [(1+x)^f(1+y)^r−1],
    2^(f+r−1) [(1+y)^r−1].
Subtract and halve for the ordinary-twin quotient. Setting x=t,y=t²,z=t recovers Hamming grading; the blue parity reduces to the old [Lucas law](https://github.com/eliottcassidy2000/math/commit/d6ca8d5287b8a7767708b4d6c67a45750ffbb059) because (1+t²)^r=(1+t)^(2r) mod 2. In particular, an odd Hamming layer has no mirror loops; for an even layer, remove the marked mirror loops before imposing pairwise black multiplicity parity on all lines.

## A new cut rule after halving black

For c≥1 there are no blue lines or mirror loops at all. The fundamental twin quotient has degree D M_u/2, with exact 2-adic valuation
    c−1 + v2[binom(f,a) binom(r,b) binom(r−b,c)] + [u not self-converse]
on nonempty layers. Therefore:
- If c≥2, **every cut** has its raw black-line count divisible by four, although individual multiplicities are only guaranteed divisible by two.
- If c=1, the half-black graph itself has odd-degree boundary equal to all self-converse nodes precisely when binom(f,a)binom(r,b)(r−b) is odd, otherwise it has no odd boundary.
- For a=b=0,c=1 (one unilateral tile flip), the quotient degree is r M_u. If n=2k then r=(k−1)^2; if n=2k+1 then r=k(k−1). Thus the raw black-line count across any cut is 2 times the number of self-converse nodes on one side mod 4 when n≡0 mod 4, and 0 mod 4 otherwise. This recovers a version of the old blue odd-boundary read from selected black moves alone, after retaining and then identifying exactly the twin bit.

The distinction echoes the [11-torsion balance](https://github.com/eliottcassidy2000/math/blob/a7f4a51ecf071b3bbddfe52c47d53b379ec8be73/05-knowledge/results/eleven_torsion_divisor_balance_20261208/README.md): a parity read can be correct before folding and yet fail to say what the halved graph remembers. Here the lost information can be assigned locally to either an ordinary twin or a fixed loop.

Run `node replay.js` for the full cube and converse-merged audit at orders 3 to 6.
