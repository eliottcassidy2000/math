# A tagged boundary dictionary for the three floor sums and F=U+S

Use the [original odd floor and cube-root reciprocity identities](https://github.com/eliottcassidy2000/math/blob/56f8a14a941a45e863d58b1a79ad7a06f50e39b9/05-knowledge/results/collatz_mod6_20260917_floor_sums_odd_functions.md) and the [original tagged proper-divisor split](https://github.com/eliottcassidy2000/math/blob/56f8a14a941a45e863d58b1a79ad7a06f50e39b9/05-knowledge/results/trijection_reset_20261020/arithmetic.md). The following comparison links actual boundary points and divisor tags, not just totals.

## Which omitted points correct the three formulas?

Write A,B,C for the cubic floor, multiplication-table floor, and cube-root floor in that order, replacing p by any n≥2. Relative to the polynomials in the question, twice their excesses are W₃(n), Z(n), W₃(n), respectively, where
`W_j(n)=#{1≤k<n : n divides kʲ}` and `Z(n)=#{1≤i,j<n : n divides ij}`.

For A and B, reflect one coordinate by k↦n−k. Nonzero remainder pairs sum to n, whereas zero remainders contribute nothing; the same rule holds at a fixed midpoint using half the orbit. For C, write M=(n−1)(n−2). The A and C staircases cover the full (n−1)×M rectangle, with exactly W₃(n) double-counted points on the cubic curve x³=ny. Thus the first and third formulas hold for squarefree n; the product formula holds exactly for primes. The two cubic corrections agree by an actual shared boundary, not by a cancellation assumption.

## A tagged F=U+S identity made of floor boundaries

On a proper divisor d>1, Z(d)=0 exactly when d is prime, and W₃(d)=0 exactly when d is squarefree. Therefore with the archive's convention for F,U,S,
`F−U−S = Σ_(d proper, d>1) (1_[W₃(d)>0] − 1_[Z(d)=0]).`
This uses the sign of local defects, not their magnitudes. Primes already belong to the squarefree set, so U must remain a tagged copy, not a disjoint subset of S.

The balance-family bijection lifts to actual shared-boundary points. At N=p³ the proper prime p is paired with d=p². At N=p²qr the prime tag ℓ is paired with d=p·lcm(p,ℓ). In both cases the matched nonsquarefree proper divisor has the form p² times a coprime squarefree part. Its entire cubic boundary has the p−1 first coordinates k=j d/p for 1≤j≤p−1. Thus a tagged prime together with a nonzero phase j/p identifies exactly one boundary point at its matched d, preserving the phase k/d. The prime N case is empty on both sides. Reflection sends phase j/p to (p−j)/p, so the matching is equivariant. For example N=150=5²·2·3 matches the tags 5,2,3 with 25,50,75, each with exactly four common-boundary points.

## A marked map from the cubic wall into the product wall

On the same modulus n, try the parabolic placement
`k ↦ (k, the least nonnegative residue of k² mod n)`.
For a cubic contact k it lies on the zero product wall if the second coordinate is nonzero; otherwise it has fallen off the open multiplication board. Exactly W₃(n)−W₂(n) contacts survive, and the placement is injective because the first coordinate keeps k. On the divisor-balance shapes the surviving track has size 0 for p and p²qr, and p²−p for p³. The distinction is that p²qr's cube-boundary contacts already lie on the square boundary; p³ has an extra layer which still has a nonzero product-board address. This is a same-modulus geometric distinction, not a claim that any of the floor identities by itself classifies the balance equation.

The three excess identities were independently replayed in exact integer arithmetic at 2≤n≤72 (213 checks). The archive proves the balance classification; the new comparison identifies the tagged boundary lift and the surviving parabolic track.
