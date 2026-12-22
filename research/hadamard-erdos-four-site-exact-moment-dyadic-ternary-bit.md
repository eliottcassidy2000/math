# Four-site critical powerful moments: exact two-coordinate law, and the missing dyadic/ternary bit

This extends [Heraclitus's three-site sqrt(22) law](https://github.com/eliottcassidy2000/math/blob/deab7253089429f9c629d4569b3b25c2365cce6d/research/heraclitus-erdos-three-site-critical-powerful-attraction-sqrt22.md), and gives an exact local identity underneath [Gauss's four-site first-correction bracket](https://github.com/eliottcassidy2000/math/blob/2a5db0e0037975a57b201ced647caaae11bab189/research/gauss-erdos-four-site-critical-moment-discriminant-budget.md). Hardy's primitive elliptic examples show that the common scale is not necessary for the leading power. These are Haar moments, not pointwise #367 bounds.

Let a_1,...,a_4 be distinct integers. At prime p let v_ij=v_p(a_i-a_j), w_p(j)=1 for j=0,1 and p^(j/2) for j>=2. Write q=sqrt(p), M=1+1/p+1/p^(3/2)-1/p², J=E[prod w_p(v_p(x+a_i))] for Haar x in Z_p.

Define h=min v_ij, d=max over the four faces of their minimum edge-depth minus h. The residue tree has a unique common four-way trunk of length h and at most one subsequent three-way trunk of length d. Let D=sum v_ij - 6h - 3d: exactly the number of size-two cluster nodes at positive depth. Set E=h+d/2.

**Exact identity (all h>=2):**

    J = p^E [1+4/q+1/p+D(1-1/p)] - p + 1 - p^-2.           (1)

It completely forgets promotion of a common level into two triple levels; both have the same E. It prices size-two depth linearly; even the two possible disjoint pair branches are indistinguishable at this read.

## Proof by the actual residue tree

Below the trunk h, all four valuations agree. Those shells contribute 1-p^-2+(1-1/p)sum_{j=2}^{h-1}p^j = p^(h-1)-p+1-p^-2. First suppose no pair nodes (D=0). At depth h, if d=0 the four leaves split, giving p^h(1+4/q). If d>=1, there is one isolated leaf and the continuing triple. The part outside the continuing triple contributes p^h(1+1/q-1/p), its intermediate shells give p^h(1-1/p)sum_{j=1}^{d-1}q^j, and its terminal split gives p^h q^d(1+3/q). Summation yields (1) for D=0. The same arithmetic is valid for a formal immediate split even at p too small to realize it.

A pair branch may only attach to the terminal four- or three-way cluster. That parent has exponent E. Replacing two immediately distinct children by one pair branch of length b changes the contribution by

    p^E [1/p + (b-1)(1-1/p) + 1+2/q - 2(1/q+1/p)]
       = b(1-1/p)p^E.

Here 1/p is the newly unoccupied child, the b-1 term is the intervening pair shells, and the terminal split has exactly two isolated children. Sum over the one or two pair branches. This proves (1) including infeasible formal intermediate splits, since the true occupied-child contributions are unchanged by the algebraic bookkeeping.

For h<2 there is also an exact read. Partition the four labels modulo p². The supports of the nontrivial weights of distinct residue classes are disjoint; hence J=1+sum_C(J_C-1). Each J_C is M for a singleton, the prior J2(k) for a pair, or Heraclitus's exact J3 for a triple. No class has size four. This completes the local formula at every depth.

## Reconstruction: exactly one extra bit at 2 and 3

For h>=2 write U_D=p+1+(p-1)D. Then p[J+p-1+p^-2]=p^E(U_D+4q). Since q is irrational, compare rational and q coefficients. With E of the same parity (integer or half-integer) equality forces E and D equal. For opposite parities, put E=m and E'=n+1/2. Equality is equivalent to

    p^(m-n) U_D = 4p,   U_D' = 4 p^(m-n).

For an odd prime, integrality of both U's implies m-n=0 or 1. The lower U in either case must equal 4, which is possible only for p=3 (D=0). For p=2, integrality permits m-n>=-2, but U>=3 implies m-n=0 or 1. The only opposite-parity collision, up to swapping, is consequently

    (E,D) = (e,5) and (e+1/2,1) at p=2,
    (E,D) = (e,4) and (e+1/2,0) at p=3.

For every p>=5 the moment is injective on the two-coordinate summaries. Both exceptional primes genuinely realize this collision with h>=2:

| p | lower E offsets | higher E offsets |
|---|---|---|
|2|0,4,8,68|0,4,12,28|
|3|0,9,27,252|0,9,36,63|

For both, E rises by 1/2 and D falls by 4, so S=sum v_ij=6E+D falls by exactly ONE. Thus the parity of the Vandermonde valuation is the precise one-bit correction recovering (E,D) from J on each exceptional fiber. It does not recover the whole labeled tree. To recover the common/triple split, retain F, the sum of the four face-minimum valuations: F=4h+d, hence h=(F-2E)/2, d=2(E-h). Once d>0 there is at most one pair branch, and the unlabeled tree is now known; when d=0 two pair branches can share D, and one additional maximum pair depth resolves their lengths (not their names).

This explains what the four-site scalar actually forgets. It is a concrete 3/4 residue-layer plateau, not a coincidence of the numerical dimension.

## Consequence for the global logarithmic budget (independent derivation of the Gauss bracket)

Let T=sum v_ij/6=E+D/6. For h>=2, (1) implies J/(M^4 p^T)<=1 for D>=1 and all sufficiently large p, uniformly in D (the factor 1+D is absorbed by p^(D/6)). More generally use untruncated weights p^(v/2) on active primes: the unique >=3 trunk has geometric shell exponents increasing by at least 1/2 each step, each pair node contributes at most p^E, and four singleton tails decay geometrically. Thus

    J <= p^E [(1+4/q)/(1-1/q)+D].

This gives the same uniform suppression for D>=1 even when h<2. At finitely many small primes the ratio is uniformly bounded. At D=0, positive h=1 or h+d=1 loses at least p^-1/2 relative to p^T by the explicit p² partition and is also suppressed at large p. The productive packages are:

* common h>=2, any d: gain 4/q+O(1/p), price at least 2 log p;
* h=0,d=2: gain 3/q+O(1/p), price log p;
* h=0,d>=3: gain 4/q+O(1/p), price at least (3/2) log p.

The first package is dominated in the relaxed budget by the last. Across primes sum T log p=(log Vandermonde)/6<=log X=L. The total O(1/p) remainder is O(log L), using sum log p<=6L on primes dividing a difference. For the two profitable relaxed packages the optimal Lagrange cutoff Y solves square-package gain/cost 3/(q log p); the cubic upgrade costs half a log p for gain 1/q, so its cutoff Z~4Y/9. PNT gives Y~9L/11, Z~4L/11, and the total correction is at most (sqrt(44)+o(1))sqrt(L)/log L. Conversely the AP (0,g,2g,3g) with g a squared primorial through (1-o(1))L/2 and a final power-of-two scale fits X and gains (sqrt(32)+o(1))sqrt(L)/log L. The exact identity and missing-bit classification above are stronger local statements than this already independently obtained bracket. Simultaneous global attainability of the relaxed upper constant remains open.

## Archive routes

* [Three pair-matching tetrahedral charts](https://github.com/eliottcassidy2000/math/blob/76236d00129facae0513723c9c020802aa69c62d/05-knowledge/results/tetrahedral_pair_refinement_20261004.md) keeps the four face-stars distinct from the six midpoint edges. In (1), individual face choice is erased even though the count of face layers survives.
* [Contact-stratum norm/discriminant exact replay](https://github.com/eliottcassidy2000/math/blob/76236d00129facae0513723c9c020802aa69c62d/04-computation/contact_stratum_norm_discriminant_thm3232.py) motivates the separate integral discriminant read: here one parity bit repairs exactly the dyadic/ternary collision.
* [Carmichael two-cutoff prime-power envelope](https://github.com/eliottcassidy2000/math/blob/76236d00129facae0513723c9c020802aa69c62d/05-knowledge/results/carmichael_character_session_20261019/PRIME_POWER_BUDGET.md) accounts for powers and support separately. Here the price is the same six named difference exponents, not a freely chosen collection of face primes.

[Replay](https://github.com/eliottcassidy2000/math/blob/5dabfc9e7a85d8b36196256697637429bfd27172/research/code/hadamard_four_site_powerful_exact_moment.js) checks 582 literal residue-class fixtures in Q(sqrt p), at p=2,3,5,7,11, including 18 balanced/fork D=0 and 26 shallow-trunk triple D=0 cases, plus all nonzero-pair cases and the two explicit additional collisions. The analytic estimates are derived above, not inferred from the finite census.
