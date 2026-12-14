# Periodic Gilbreath top bands have an exact wedge-cover dichotomy

Take an eventually periodic nonnegative integer tape with values in [0,M], M>0. Iterate adjacent absolute differences, and mark only cells of value M. A cell with left endpoint x and depth t owns its full ancestor interval [x,x+t]. In the strict wedge x>c t with c>0, measure overlap as excess multiplicity, not pairwise intersection. This is a synthetic top-band result, not a theorem about prime gaps.

On the periodic tail:

- If the repeating word contains any **intermediate value** (strictly between 0 and M), all sufficiently far-right top-band requests have a disjoint wedge cover.
- If the tape uses **only 0 and M**, and both occur, a **nondyadic** least period makes any wedge cover impossible: at every fixed tail column there are marked cells at arbitrarily large depths.
- If that nonconstant two-value tape has least period **L a power of two**, every column has the same deepest marked cell. Its depth determines an exact greedy overlap recurrence, and the minimum overlap through column N grows logarithmically with an explicit coefficient.

The constant tapes are degenerate: constant zero has no marks, and constant M needs only singleton cones.

## The last nonzero row is a full horizontal band

For the intermediate-value case use the [top-color shielding rule](https://github.com/eliottcassidy2000/math/blob/e9ebbe64cc6e27f7b91f08e998b179d37936bcac/research/gilbreath_arbitrary_cap_maximum_runs_truncated_mergers_20261214.md). A marked interval lies inside one maximal {0,M} run. The runs are uniformly bounded on a periodic tail with an intermediate value. Their whole cones are disjoint and fit the wedge as soon as the left endpoint is far enough right. At a tail cutoff inside a run, use the hull of just its remaining sites. Thus there is zero required overlap in this case, not just a finite upper budget.

For the two-value case divide by M. The rule becomes binary XOR, with update B=I+S on a cyclic vector of period L and S the shift. Suppose some fixed coordinate x has no marked cells after time T. For every j≥0 the value (S^j B^T v)(x) then vanishes, since S^j=(I+B)^j and each term is a later time at x. It follows that B^T v=0 as a vector. Raise the exponent to a power of two Q≥T: then (I+S^Q)v=B^Qv=0. Thus Q is a period of v, so its least period is dyadic. Conversely a dyadic period L gives B^L=0. This also shows that when L is not dyadic, **every** column fails the individual wedge test eventually, regardless of overlap.

Now let L be dyadic and K be the first zero row number. Since B^(K−1)v lies in the kernel of B and is nonzero, it is shift-invariant and thus identically one. This is the last nonzero row. Every shallower marked interval is contained in the depth-(K−1) interval at its own left endpoint, and the latter intervals have equal length and are all maximal. Equivalently, if V(z) records one period over F₂, then K=L−ord_(z+1)V(z), because I+S acts, up to a unit, as multiplication by z+1 in F₂[z]/((z+1)^L). For least period L≥2, K>L/2 because (I+S)^(L/2)=I+S^(L/2) does not annihilate v. Every K from L/2+1 through L occurs: take V(z)=(1+z)^(L−K).

## Exact cover and overlap logarithm

Retain all marked requests whose left endpoint lies in [A,N], for a tail starting coordinate A>c(K−1). The [canonical cut ledger](https://github.com/eliottcassidy2000/math/blob/6d3fb6029f7bc4a9da9c20adee4153f62b0d3aa9/research/ramanujan_gilbreath_wedge_cover_exact_overlap_ledger_20261214.md) groups consecutive maximal intervals. As we cut between [x,x+K−1] and [x+1,x+K], *every cut* has the same top overlap, K−1 sites, and the same price w=K(K−1)/2. The task is exactly to minimize the number of groups.

A group starting at a can end at max b=a+ceil(a/c)−K, since its hull right endpoint is b+K−1 and the wedge is strict. Greedily taking this last b minimizes the number of groups: starting later never decreases the furthest allowable end, so the j-th greedy endpoint is at least the j-th endpoint of any other feasible grouping. Define
[
a_0=A,\qquad a_{j+1}=a_j+\lceil a_j/c\rceil-K+1.
]
The exact minimum excess is w times the number of indices j≥1 with a_j≤N. This includes the strict-boundary rounding, not just its continuous approximation.

Put ρ=1+1/c. The recurrence is a_(j+1)=ρa_j−(K−1)+ε_j with 0≤ε_j<1. Since A>c(K−1), subtracting c(K−1) gives a positive geometric lower bound; summing the bounded errors gives a geometric upper bound. For fixed A,c,K,
[
\mathrm{overlap}(A,N)=\binom K2\,\log_{1+1/c}N+O_{A,c,K}(1).
]
Thus there is no finite-duplication cover of the whole dyadic but varying tail, although the deepest mark is uniformly bounded. For the alternating tape K=2, the wedge x>3t charges one duplicated cell per multiplicative growth of 4/3 in column position. A word of power-of-two least period L with odd Hamming weight has K=L, so the price per cut is the triangular number L(L−1)/2. This is a literal rate for the maximum-color geometry, not a periodicity assumption on primes.

The deepest-row reduction and greedy counts match direct cut dynamic programming on 810 combinations of nonconstant words of provided periods 2, 4, 8 and slopes 1, 3, 7. The [Chase–Hunter–Tao deterministic inverse theorem](https://arxiv.org/html/2607.08712v1#S1.SS4) concerns long shallow two-value blocks under prime-gap-type hypotheses. The calculation here only tells what a periodic two-value block would cost after it has been identified; it cannot supply such a frontier for primes. The older [Rule 30 dyadic wrap-prefix atlas](https://github.com/eliottcassidy2000/math/blob/17fec889c635afcdee6d7750133e3a2f18e07287/01-canon/theorems/THM-3493-rule30-dyadic-wrap-atlas.md) likewise makes the shift period part of the boundary read, but its nonlinear update does not license the XOR proof above.
