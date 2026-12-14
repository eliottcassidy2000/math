# Polynomial middle tapes: sharp wheel ranks with multiple movable labels

Combine [Weil's cubic two-end rank 81](https://github.com/eliottcassidy2000/math/blob/31668691a6149d2d6b73008177ffd20474c85ec7/research/gilbreath_cubic_middle_prime_wheel_rank81_20261214.md) and [the multi-hole integral gluing law](https://github.com/eliottcassidy2000/math/blob/c0e56c33003abb2920230379314814fa94ed38ac/research/gilbreath_multi_hole_prime_gluing_rank_and_integral_stability_20261214.md). Let the middle be the N offsets f(0),…,f(N−1) of degree at most d>=1, and allow a,b movable labels at its left and right. At an odd prime p let h_p be the number of residues the middle misses. The local rank on the complete endpoint alphabet is 0 if h_p=0, otherwise
```
R(h_p;a,b) = 1 + Σ_{i=h_p−min(a,h_p−1)}^min(b,h_p−1) binom(h_p,i).
```
In particular h_p>a+b has rank one. Use even offsets for a prime gap tape, so the prime 2 has rank one. We treat admissibility, not the prime realization of an arbitrary polynomial tape.

## Small primes, plus a short interval of large primes

Only odd primes
```
p ≤ d(a+b)+1,  or  p=N+h prime with 2≤h≤a+b
```
can contribute **rank greater than one**. To see this without a value-set classification, suppose the complete image of f mod p misses exactly m≥1 classes. Compare its missing multiset (one per missing class) with its excess multiset (m_y−1 copies at each repeatedly attained class). Both have size m and disjoint support. If dm≤p−2, then for k=1,…,m the polynomial f^k has degree ≤p−2, so its sum over the field vanishes, as does the uniform sum of y^k. Thus the two multisets have the same first m power sums. Since m<p, Newton's identities then give identical root polynomials, contradicting disjointness. Therefore at p>d(a+b)+1, a nonpermutation already misses more than a+b classes on the whole field, and its restriction cannot help. If f permutes, the N-point middle misses max(p−N,0) classes. One hole gives only separate filters, hence rank one; the stated restriction follows.

## Exact maximum for fixed N,d,a,b on complete integer endpoint banks

At each odd p≤N+a+b independently take the maximum local rank over degree≤d polynomials mod p evaluated at j=0,…,N−1; a constant residue polynomial always gives some positive rank. Multiply the local maxima. The preceding bound reduces this to a finite small-prime search with at most a+b−1 explicit larger-prime candidates. For any larger candidate p=N+h, a linear polynomial attains R(h;a,b); nonpermutations have rank one there. For a small prime, just enumerate its finite polynomial choices (or use a value-set formula).

Proof of attainability: choose optimizing coefficient residues simultaneously by CRT, also choosing constant reductions at irrelevant odd p≤N+a+b to avoid a total veto. Choose nonnegative integer coefficient representatives; add a multiple of the CRT modulus to the linear coefficient so the tape is increasing, and multiply by 2 to ensure even offsets. This preserves every image cardinality at the odd primes, and one can subtract the constant term to anchor the first middle label at zero. For each side, every category combination in the local alphabet can be assigned to a labeled tuple of endpoints by CRT: assign its hit holes to appropriate slots, fill any spare slots with a middle-hit class, and choose representatives in increasing order beyond the appropriate side of the middle. Include the rank-one prime filters as well. For p>N+a+b the whole tuple has too few sites to cover the field. Hence the complete integer compatibility matrix attains the tensor product. The tensor has only unit nonzero Smith entries, so the maximum rank is exact over every field. No prime tuples are asserted present merely by this construction.

## Cubic middle, two labels on each end: exact 151,263 maximum

For d=3, a=b=2 and N>=13, ranks for h=1,2,3,4,≥5 are 1,3,7,7,1. The only small odd primes are 3,5,7,11,13; their maxima are respectively 3,7,7,7,7. Examples are constant functions at 3 and 5, x³ at 7 and x³+x at 11 and 13. Direct image counts for x³+x at 11 and 13 are 7 and 9, giving exactly four holes. All small-prime maxima follow also from the absolute ceiling 7 and h≤2 at p=3.

The remaining factors come from N+2 (rank 3), N+3 (rank 7), N+4 (rank 7), when prime and above 13. For N even only N+3 can be prime; for N odd the largest extra factor is 21, attained when **N+2 and N+4 are twin primes**. Thus the sharp global maximum in this family is 3·7⁴·21=**151,263**. It already occurs with N=15, where the two exceptional primes are 17 and 19. A concrete increasing even polynomial is
```
f(j)=2(3667665 j³ + 3972255 j),   0≤j<15.
```
Its coefficients solve the local choices just stated, with the reduction linear at 17 and 19. These are the actual integer middle offsets; choosing endpoint category representatives on the two sides attains the stated admissibility rank. The twin-prime role here is only an exact role for existing primes 17 and 19 or for any proposed N; it makes no claim about the infinitude of such pairs.

Archive routes: [affine two-hole address](https://github.com/eliottcassidy2000/abstract-structures/blob/92bcf35676ce06c42e948df4f4d41697bb13e333/cards/marked-ray-escape/gilbreath-affine-two-hole-wheel.md) for retaining the real endpoint type instead of its separate marginal; [odd-degree bank and palette frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/frobenius-odd-residue-minimal-alphabets-and-bank-frontier.md) for separating vocabulary size from jointly usable probes; and [split/nonsplit quadratic descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/odd-field-split-nonsplit-descent-density.md) for counting charts by exact local exceptional types. This gives a uniform fixed-degree locality theorem and a sharp new finite rank, not a proof of the integer Gilbreath wall.
