# Repeated Clifford orientation support banks: the entire robust Moore tariff

2026-12-22. Extends [Kaczynski's actual Clifford orientation-support Moore equivalence](https://github.com/eliottcassidy2000/math/blob/5fbfd6bf4f19a3cae3236107bca827daef5e4412/research/kaczynski-clifford-chiral-fibers-fixed-support-moore-graph-mondrian.md) and Euler's distinct-support erasure argument to independently corrupted repeated supports. It isolates exactly when the Moore-57 existence problem matters and when it disappears from the resource count.

Setting: even coefficient rank d=m−2, m even >=4 named paths, a trusted Gram of that exact rank, and at least two Clifford chiral classes. Fix a multiset of d-path supports before the Gram. Each occurrence of a full-rank support carries its oriented Wilson read (which determines the actual chiral multiplicity); proper coefficient supports cannot see chirality even with arbitrary gauge-invariant information. Each repeated reading is separately charged and can separately be false or erased. Count only these orientation reads AFTER trusted Gram recovery; no arbitrary mixed-support measurement. Let q=2E+F+1 for E arbitrary corruptions and F flagged erasures. Put M=binom(m,2).

**Exact minimum number of support occurrences:**
- q=1: M−ex(m,{C3,C4}), the noiseless Moore-equivalent quantity.
- q=3a (a>=1): a M.
- q=3a+1 (a>=1): (a+1)M−floor(m²/4).
- q=3a+2 (a>=0): (a+1)M−floor(m/2).

These are exact at ALL error/erasure budgets, not only the first erasure. Repeating supports does not reduce the distinct-bank optimum for q=2; at q=3 simply read all pairs. Starting at q=4, repetitions are essential. The degree-57 Moore question appears ONLY at q=1 in this particular resource oracle.

## Necessity and sufficiency of multiplicities

Write w_ij>=0 integer for the multiplicity of the support omitting pair {i,j}. For every partition of the m named sites into d nonempty classes there must be at least q rainbow support occurrences, counting repetitions. Necessity: assign one orthonormal vector to each class. All nonrainbow supports have proper coefficient span and thus cannot distinguish any two chiral multiplicities. If there are <=2E+F rainbow occurrences, erase F if available and split the remaining false replies between the two chiral states. Sufficiency: for an arbitrary rank-d list choose a complete rank flag, color by first flag level, and every rainbow support is full rank, so at least q occurrences have injective chiral reads. After F erasures and E wrong answers the remaining correct oriented chiral decodings are a strict majority (or use minimum-distance comparison between candidate chiral classes).

Since d=m−2, the only nontrivial partition shapes are one triple and two disjoint pairs. Thus the exact multicover constraints are
    w_ij+w_ik+w_jk >= q  for every triple i,j,k,
    w_ik+w_il+w_jk+w_jl >= q for every disjoint pair {i,j},{k,l}.
There are no other shapes. Minimize sum_(i<j) w_ij. At q=1 we may cap w at one, so Kaczynski's triangle/square-free omission graph is precisely recovered.

## Integer triangle multicover lemma with signed variables

Let x_ij be ARBITRARY INTEGERS (possibly negative) on K_m, m>=3, and suppose every triangle sum is >=b, where b=1 or 2. Then
    b=1: sum x_ij >= M−floor(m²/4),
    b=2: sum x_ij >= M−floor(m/2).
For m=3 the triangle constraint itself proves this; for m=4 summing all four triangles counts each edge twice, giving bounds 2,4. For the induction m>=5, if every x>=1 then sum>=M, already sufficient. Otherwise choose an edge uv with x_uv=k<=0. For every other v' the triangle forces x_uv'+x_vv'>=b−k. The total incident edge contribution of the two removed vertices is at least
    k+(m−2)(b−k)= b(m−2)−(m−3)k >= b(m−2).
On the remaining m−2 vertices apply the induction. Indeed the change in M−floor(m²/4) is m−2, and in M−floor(m/2) is 2(m−2). This is an integer argument, not a fractional triangle-cover relaxation, and importantly survives negative shifted weights.

For q=3a+b, subtract a from EVERY pair multiplicity, obtaining signed x with triangle sum>=b. Thus the above minima yield the required lower bounds for b=1,2 even if some supports occur fewer than a times. If b=0 simply sum all triangle inequalities to obtain total >=qM/3=aM.

## Attaining constructions and cross constraints

- q=3a: put multiplicity a on all pairs. Each triple gives 3a, each crossing set 4a.
- q=3a+1, a>=1: put a on all pairs and one additional on pairs WITHIN either side of a balanced bipartition. Every triple contains an internal pair; any four crossing pairs already have baseline 4a>=3a+1.
- q=3a+2: put a on all pairs and one additional on every pair EXCEPT a maximum matching. A triple misses at most one of its three extras; a two-pair crossing misses at most two of its four extras. Hence the crossing total >=4a+2>=3a+2.

These attain the lower bounds, proving the entire formula. At q=1 the bipartition construction fails the crossing condition: two sites in each side can give zero crossing weight, explaining why the extremal Moore graph genuinely enters there. At q>=2 the exact triangle lower bound is already attained while respecting every crossing.

Optional rigidity at q=2 for even m: induction proves the count; there is also a direct structural proof that ALL optimal banks have multiplicities 0 and 1 and omit exactly a perfect matching. Let Z be the graph of zero edges. It contains no triangle or square by q>=1. Each length-two wedge in Z forces its endpoints' edge weight >=2, with distinct endpoints for distinct wedges because no squares; these are excess above the weight-one baseline. Thus total weight >=M−|E(Z)|+Σ binom(deg_Z,2)=M−Σ deg_Z(2−deg_Z)/2>=M−m/2. Equality forces every zero-graph degree 1 and no excess, hence perfect matching. For q=3 average triangle equality forces all triple sums 3; for m>=5 subtracting triangle equations then gives every pair weight one (m=4, equal opposite-edge weights and crossing constraints also force one). This proves the first two robust optima are intrinsically unlike the noiseless Moore geometry.

## Concrete budgets

For m=3250, d=3248 (hypothetical 57-Moore optimum q=1 equals 5,187,000), M=5,279,625:
    q=2: 5,278,000
    q=3: 5,279,625
    q=4: 7,918,625
    q=5: 10,557,625
    q=6: 10,559,250.
For q=2 and3 these include respectively one erased read and either two erased or one corrupt read. For q=4, three erased or one corrupt plus one erased read both yield the same exact budget. All numbers count charged occurrences, not distinct named supports. No rank-57 graph existence claim.

Exact finite control: exhaust all six complementary pair weights in {0,...,q} for m=4, q=1..8. Minimum values were 3,4,6,8,10,12,14,16, matching the formulas. The cap q is without loss because replacing a weight >q by q cannot hurt any covering constraint.

## Archive transfers
- [Coupled-remainder fractional covering triangle](https://github.com/eliottcassidy2000/math/commit/8308f7c8823eae765266734b5d0c438c7856283e) gives a true fractional pair-channel LP; here the integer shifted-triangle lemma sees the mod-3 residue price that an averaged LP misses.
- [Tournament polygon triangulation diagonal-cover rank](https://github.com/eliottcassidy2000/math/commit/0b5a43ed3658ccbd2dcccb51aaa014ef4ec88ea2) retains named missing diagonal coordinates. Here complementary pairs are actual missing named supports; two different fault budgets constrain their omission geometry differently.
- [Independent triangle-bank polytope and block minimum](https://github.com/eliottcassidy2000/math/commit/70ad658f2d437a14a46c613ffe620e96a16095d7) retains thresholded triangle completion, not a scalar total. Here the two residue classes in the robust budget encode two different integer triangle covers.

This is an exact robustness extension of the finite noncommuting orientation-support/Moore dictionary, not a disproof of the original Moore-57 conjecture, a claim about correlated instrument errors, or an optimum for arbitrary noncommuting mixed reads.
