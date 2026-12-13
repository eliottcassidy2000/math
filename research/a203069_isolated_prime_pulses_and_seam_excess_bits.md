# Isolated-prime pulses in A203069 and a two-bit test for the 64-row seam

We take the reported displacement bound |a(n)−n|≤8 for [OEIS A203069](https://oeis.org/A203069) as input, not as a claim proved here. The greedy rule is to choose the least unused positive integer whose sum with the previous term is odd and composite. The first result below is a number-theoretic consequence of bounded displacement. The separate seam result is a compatibility filter on candidate 216- and 218-error boards. It does not identify either integer with an A203069 event.

## The sequence is identity plus isolated-prime transpositions at leading order

A step is a rejection if it does not take the smallest unused integer of the required parity. Parity alternates, so at step j this smallest unused number b is at most j by pigeonhole. We also use the supplied permutation statement. The inverse displacement bound then gives b≥j−8. The preceding term lies in [j−9,j+7]. Except for finitely many small steps, rejection therefore implies there is an odd prime in [2j−17,2j+7], namely the rejected sum.

The exact reset law is: after time T, eight consecutive nonrejections fill the entire prefix through T+8. Every used integer at time T is at most T+8, and the prefix through T+8 contains precisely four still-unused numbers of each parity. The next eight parity-respecting minimum choices fill those holes, regardless of their internal order. One further nonrejection then sets the current value equal to its index too. In particular, a displaced position j needs some rejection among steps j−8,...,j, hence some prime in [2j−33,2j+7].

Call a prime P isolated if no other prime lies within 64 of it. Put n=(P+1)/2. For an isolated P and n sufficiently large, the nine steps from n−13 through n−5 are nonrejections, since their entire rejection windows lie between P−42 and P−2. Hence at n−5 the whole prefix is synchronized and the current term equals its index. From there through n−1 the natural candidate sums are the composite numbers 2j−1. At step n the natural sum is P, so the greedy path instead reads
```
index     n−1   n     n+1    n+2   n+3
term      n−1   n+2   n+1    n     n+3.
```
The chosen sums are P+2 or P+4, both composite by isolation, and every smaller same-parity candidate has already been used except when explicitly chosen at n+2. The path is now synchronized again. It remains so while the natural adjacent sums have no new prime. Thus an isolated odd prime gives exactly the transposition (n n+2) on its local affected interval.

Apply the [fixed-tuple upper-bound sieve, Green–Tao eq. (1.8)](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.538.pdf#page=5) to each fixed nonzero gap of absolute value at most 64. The number of primes up to 2X+O(1) that are not isolated is O(X/log² X). Each can affect only a bounded number of indices by the rejection/reset window above. Hence, uniformly outside O(X/log² X) indices n≤X,
```
a(n) = n + 2·1{2n−1 is prime} − 2·1{2n−5 is prime}.
```
In particular each of +2 and −2 occurs π(2X)+O(X/log² X) times as an index displacement. The displaced set has size 2π(2X)+O(X/log² X), while larger displacements have only O(X/log² X) occurrences. Likewise each isolated pulse contributes two +3 and two −1 consecutive jumps, and all other non-1 jumps occur only in the exceptional neighborhoods. This distinguishes the rare prime-cluster phenomena behind the sharp worst-case 8 and 11 from the ordinary leading mechanism. It does not use Hardy–Littlewood lower bounds.

## A separate 64-row filter: the first two bits of half excess have bounded degree

For a candidate unrestricted additive seam board at M=216 or 218 total errors, both halves of every linear direction cost at least 52 by the [existing gap and cross-cost reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/ef31dba419a1190f9643fef9446498664038c4a8/matrix-tournament/additive-repair-gap-at-thirty-two-rows.md). For nonzero h∈F₂⁶ let a_h be the excess of their combined cost over 104, divided by two, and set a_0=0. The [Walsh/divisible-code conversion](additive_seam_64_divisible_lengths_216_floor.md) says the columns h with multiplicities a_h, after optionally adding eight copies of one nonzero column, have all evaluation weights divisible by 16. Their uncorrected total is A=(31M−6552)/2, namely 72 or 103.

Polarizing evaluation weights on a set of coordinate basis directions gives, for degree j≥1, the signed factor (−2)^(j−1) times the corresponding monomial sum of column multiplicities. Thus mod 2 the first bit b_h=a_h mod2 is orthogonal to all multilinear monomials of degrees 1 through 4; the eight-column correction does not change that bit. To add orthogonality to the constant monomial, put a bit at h=0 if and only if A is odd. In six variables, the orthogonal complement of the degree-at-most-four Boolean polynomials is exactly the affine functions: all affine functions are orthogonal (each product has degree below six), and the dimensions are complementary. Since the augmented bit at zero is A mod2, there is a linear form L such that
```
a_h mod 2 = (A mod 2) + L(h),    for h≠0.
```
For 216 this means either zero or 32 of the 63 half-pair excesses are odd. For 218 the number must be 31 or 63.

On the nonzero columns, the support of this affine bit is itself 16-divisible (it is an affine hyperplane, a linear hyperplane punctured at zero, the entire punctured space, or empty). Subtract b_h and divide all multiplicities by two. The resulting c_h=floor(a_h/2), with at most four extra copies of the same correcting column, is 8-divisible. Its total is even in both candidate cases: before correction it is 36 or 20 in either case. Polarizing again yields orthogonality of c_h mod2 to every degree-at-most-three monomial, hence the second bit is a degree-at-most-two Boolean function, with value zero at h=0. Thus every proposed 216- or 218-error search can parameterize the first two bits of the 63 pair excesses as one linear/affine layer and one quadratic layer, instead of independent integers. This constrains the endpoints but does not yet exclude either. The known 64-row bracket remains 216–224.

The shared mechanism is finite local accounting: the prime pulse must clear all outstanding parity slots before it is isolated, while the seam excess must retain mutually compatible Walsh marginals before it is realizable. Number-theoretic isolation is not being used as a substitute for a seam compatibility proof.


## The second-order correction detects three specific prime gaps

Put T_d(X)=#{p≤2X : p and p+d are prime}, for d=2,4,6. Group primes into connected clusters when consecutive gaps are at most 128. Every prime in a cluster of at least three is part of a prime triple in a bounded interval of length 256: use two neighboring positions or the first or last three. The same fixed-tuple upper sieve gives O(X/log³ X) such primes and hence O(X/log³ X) affected sequence positions. Different clusters are separated enough for the previous reset argument to apply independently. Clusters intersecting the counting endpoint only matter in bounded windows because each displaced position needs a nearby prime.

For a two-prime cluster P=2n−1 and P+2h, the path starts synchronized. A row below gives the sequence of displacements from n onwards before returning to zero; it follows by choosing the least unused value of the correct parity and rejecting sums P and P+2h only.
```
gap        displacement word           nonzero entries
2          4,0,0,0,−4,0                2
4          2,2,2,−2,−4,0                5
6          2,0,−2,0                    2
≥8         two separate 2,0,−2 pulses  4
```
For gap 6, the second prime is skipped: at its nominal position the previous term is still displaced, and the actual selected sum is P+4. In the last row the state has reset before the second prime can affect a computation. All tested sums in these pulses lie near the two prime positions. As before the distant primes cannot change them.

Let D(X) count nonfixed positions through X. Summing singleton and pair pulses gives the exact second-order comparison
```
D(X) = 2π(2X) − 2T_2(X) + T_4(X) − 2T_6(X) + O(X/log³ X).
```
The count of displacement +4 is T_2+O(X/log³ X), and the count of displacement −4 is T_2+T_4+O(X/log³ X). Accordingly the signed displacement counts and D recover the counts of each of gaps 2,4,6 separately to O(X/log³ X). Nothing here proves a prime-pair asymptotic or establishes the assumed sharp displacement bound.

## Update on the exact 64-row bracket

After this note's endpoint filter, [Littlewood's anchored-group argument](https://github.com/eliottcassidy2000/math/blob/3898b6f47885986a2c1e98fbb0c2fdb3612c9b90/research/littlewood_additive_seam_exact_64_by_anchored_groups_20261213.md) ruled out 52 and 54 at 32 rows and closed the unrestricted 64-row bracket at 224. The low-bit conditions above remain valid necessary tests for those candidates, but they are now superseded by the sharper local exclusion in this dimension. Feeding H=224 into the [divisible-code iteration](additive_seam_64_divisible_lengths_216_floor.md) gives floors 908 at 128 rows, 3652 at 256, and 14640 at 512. These are lower bounds, not constructions.
