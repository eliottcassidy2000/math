# Exact Bernoulli 2/3 seam law, raw cubic pressure, and the 3/5 maximum-fiber exponent
23 Dec 2026. Extends the [two-matrix 2/3 modular cycle theorem](https://github.com/eliottcassidy2000/math/commit/f6001b35c48ca9428126a74f9f9bf220cf77934d) and Euclid's [complete fiber decoder](https://github.com/eliottcassidy2000/math/commit/3a4f013c002bdec8046cff2015c669734620ffad). This is a proved deterministic asymptotic along the coprime resonance family, with no equidistribution assumption about primes.

For R=3m with gcd(m,6)=1, the bin clock is f(j)=2*3^(-1)j mod m. Its transfer type B occurs when the unique outgoing multiple-of-three physical site is the inactive endpoint; otherwise A. Expressed in the standard representatives 0<=j<m:
    m=1 mod6: B iff j=3 or4 mod6,
    m=5 mod6: B iff j=2 or3 mod6.
Indeed test j even (lower endpoint active) and j odd (upper active) against the unique multiple of3 among j,j+m,j+2m.

## Every fixed A/B word converges to an independent Bernoulli law

For a word of length K, reparametrize the uniform initial j by j=2*3^K a mod m, a=0,...,m−1. This is a permutation. At position l=0,...,K−1 the clock label is
    j_l=C_l a mod m,  C_l=2^(l+1)3^(K−l), all divisible by6.
Let x=a/m and q_l=floor(C_l x). Then j_l=−m q_l mod6. Using the two explicit B residue sets above, BOTH m mod6 choices reduce to q_l mod6 in {2,3}. Equivalently
    B_l iff fractional_part(2^l 3^(K−1−l) x) ∈ [1/3,2/3).
For Lebesgue-uniform x, these K conditions are *exactly independent* with probability 1/3 each. Proof by induction: the first K−1 frequencies are divisible by3, so their events are invariant under the translations x→x+1/3 and +2/3; the last frequency 2^(K−1) is coprime to3, so exactly one translation makes its fractional part lie in the designated middle third (including half-open boundary convention). Thus conditional B probability1/3 regardless of earlier events, and the induction applies to earlier events via x→3x. This is the actual 2/3 recursion, not a random-clock assumption.

On the mesh x=a/m, the word indicator is a union of intervals with endpoints among discontinuities of these floor maps, total O(sum C_l)=O(3^K). The elementary discrepancy of a single interval under a uniform mesh is at most 2/m. Hence for EVERY fixed word w,
    frequency_m(w) = (2/3)^(#A) (1/3)^(#B) + O(3^K/m).
The same constant works uniformly over words of length K. This is exact deterministic convergence along all m coprime to6, not along just primes or primitive orbit lengths.

## Pressure and maximum alias fiber

A mixed cycle with B nodes and successive A-run lengths r contributes product g_r, where g0=63,g1=3968 and g_(r+2)=64g_(r+1)−64g_r. Thus each occurrence of B A^r B contributes log g_r, counted once cyclically. For all-A cycles the contribution is log trace(A^length), with absolute size O(length). Let D_(3m) count distinct raw cubic score moments of the 4^(3m) lex words. Then
    lim_{m→∞,(m,6)=1} log D_(3m)/m
       = P = sum_{r>=0} (1/9)(2/3)^r log g_r.
For rigor, truncate to runs r<K: the summed mesh discrepancy is O(K 3^K/m), since log g_r=O(r+1). The omitted long runs are controlled by the frequency of A^K, because an A-run of length r>=K contains r−K+1 occurrences of A^K and r+1<=(K+1)(r−K+1). All-A cycles also have A^K at every starting point. Hence normalized omitted cost O(K[(2/3)^K+3^K/m]); the limiting series tail has the same exponential decay. Taking K=floor(log m/log(9/2)) gives error O(log m * m^(−c)), c=log(3/2)/log(9/2)>0.26, for both displayed asymptotics.

Using the exact maximal fiber transfer: all-A length-l cycle contributes exponent floor(l/2) to max fiber in base2; a mixed B A^r B interval contributes ceil((r+1)/2). Thus the identical truncation argument gives
    lim log2(maximum raw cubic fiber at R=3m)/m
       = (1/9) sum_{r>=0}(2/3)^r ceil((r+1)/2)
       = 3/5.
Evaluate by splitting r even/odd: the sum equals (1+2/3)/(1−(2/3)^2)^2 times1/9. Equivalently at large coprime resonance depths R, the largest hidden multiplicity is 2^((1/5+o(1))R), a literal 3→5 exponent from this tournament geometry.

Numerical pressure (first 150 terms; g_r positive and <=64^(r+1), giving tiny geometric series tail):
    P≈4.142964910593325,
    exp P≈62.98930251303978,
    log64−P≈0.01591817276635.
Thus asymptotically D_(3m)=exp(Pm+o(m)), losing a fixed positive entropy per three rungs even though raw cubic has very nearly 2 bits per rung (P/(3 log2)≈1.99234498). The fraction of distinct moments compared to all lex words decays exponentially. This limit counts unmarked cubic shadows, not full isomorphism classes; the two-moment or marked coefficient read still resolves every word.

Finite 3-word frequency controls at m=100003 and100019 agree with the independent product law to <0.00003 in direct enumeration. The analytic proof supplies all word lengths in the specified growing range; it does not use those samples as evidence of independence.

Three source-first links:
* [Cold gap-word affine sieve weights](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cold-prime-gap-word-affine-sieve-weights.md): named directional words require their actual joint weights. Here the exact modular reparameterization proves those weights, unlike an unproved prime-gap independence hypothesis.
* [Variable-time Collatz neutral-point receipt](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-variable-length-wheel-neutral-point-moment-read.md): the physical modular clock and ordinal phase must be distinguished; the former can be reparameterized without assuming dynamics random.
* [Fourth-moment/odd-count precision bank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/controlled-fourth-moment-versus-odd-count-bank.md): when the low projection misses a direction, identify the exact higher-bit cost. Here there is a quantitative entropy loss and largest-fiber exponent, rather than merely knowing collision exists.
No prime distribution or open Collatz claim follows, and the mixed smooth-m towers have different seam types.
