# Cyclic 49/223 — 000014: all-degree Boolean specification comparison on sampled layers
Source: [pinned standards-in-Lean opening](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000014-standards/README.md), clause-by-clause comparison concept only. Independent integer polynomial observation theorem; no cryptographic specification or Lean source is certified here.

## Joint block theorem for mixed degrees
Take all squarefree polynomials of degree <=d on {0,1}^n with integer coefficients. Observe their values on the entire weight-k layer for k in K ⊂ {d,...,n-d}, d<=n/2. The integer evaluation matrix is equivalent by unimodular row and column operations to independent blocks
    B_i(K) = [ C(k-i,j) ]_{k in K, 0<=j<=d-i}
repeated C(n,i)-C(n,i-1) times, for i=0..d, plus zero rows. In particular rank over a field and all Smith factors reduce to those small one-dimensional Newton matrices.

Proof: use the common integral ballot basis for each degree layer, as in [the preceding homogeneous mixed-width theorem](https://github.com/eliottcassidy2000/math/commit/297929577aeb60e738f296ea9048bb0c6e40dcc8). For each coefficient degree l, the vector v_{A,l} indexed by ballot A, |A|=i, evaluates on k-sets to C(k-i,l-i) v_{A,k}. Because d<=min(k,n-k), every ballot vector used in the domain also exists in each codomain basis. Reorder both bases by A. This gives B_i and multiplicities, for all degrees jointly rather than one separate homogeneous question. The rational rank is sum_i min(|K|,d-i+1)[C(n,i)-C(n,i-1)] by ordinary Vandermonde determinant.

## Arithmetic-progression index and finite-field rank
Suppose K=k0+a{0,...,s-1} inside the eligible range, a positive, s>=d+1. Then the total row lattice index in the coefficient lattice is EXACTLY
    a^E,   E=sum_{i=0}^{d-1}(d-i) C(n,i).
Indeed each block of length b+1=d-i+1 has initial square determinant a^{b(b+1)/2}: change from binomial polynomials to monomials, giving Vandermonde(a-spaced nodes) divided by product j!. Every later row is an integral combination of the first b+1 by the vanishing (b+1)-st finite difference. Multiply block indices, telescope multiplicities. In particular consecutive widths have integral index 1, not just rational invertibility.
Over F_p put P=p^v_p(a). The rank of each block is exactly 1+floor((d-i)/P). To see this, set x=k0-i+a h; its low v_p(a) base-p digits are fixed. Lucas splitting expresses C(x,j) mod p as fixed lower-digit factor times C(floor(x/P), floor(j/P)). Thus all columns lie in the span of the latter functions, and columns at j multiple of P attain all those upper-digit functions. Their evaluation on the first floor(b/P)+1 h-values has determinant (a/P)^{binom(floor(b/P)+1,2)}, nonzero mod p. This is exact rank for all primes, even where the rational determinant misses substantial multiplicity.
For d=4 and stride a divisible by p^3, each block falls to rank one. The entire observation has rank C(n,4), rather than the full sum_{l=0}^4 C(n,l). Four powers and fifth read are not equivalent in this mixed-degree model.

## Replay
403 choices of n=3..10,d<=3 and selected interior layer lists; compare direct Boolean monomial evaluation with predicted block ranks for p=2,3,5 (1,209 checks), including 432 stride-rank comparisons. All agree. Index formula is integral determinant proof.

## Archive bridges
- [Euler odd-binomial Chan–Pak polynomial clock](https://github.com/eliottcassidy2000/math/blob/53b8efa52317456d049d006299e2815178c8d905/research/euler-chan-pak-polynomial-clock-odd-binomial-tridiagonal.md): the same Newton coordinates turn a polynomial clock into a small arithmetic block.
- [Integer-valued triangle global carry conductor](https://github.com/eliottcassidy2000/math/blob/53b8efa52317456d049d006299e2815178c8d905/research/integer-valued-triangle-global-carry-conductor.md): exact finite differences separate the integer and field observability.
- [Shifted valuation Vandermonde Smith constant](https://github.com/eliottcassidy2000/math/blob/53b8efa52317456d049d006299e2815178c8d905/research/shifted-valuation-gluing-vandermonde-smith-constant.md): one-dimensional determinant valuations become a full graded data budget.
Compare Fermat's even-parity cube interpolation rank: the effect of selecting input layers is exactly characteristic-dependent. Full rank here certifies equivalence only for degree-bounded Boolean polynomials under the specified reads; no implication for arbitrary proof code or open conjectures is claimed.
