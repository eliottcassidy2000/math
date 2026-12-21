# Exact mask-pair census at every prime-power leakage delay

Use the [large-mass moment delay theorem](https://github.com/eliottcassidy2000/math/blob/a60056840cb2b9594ae86c965ce70cf41872907e/research/arithmetic-tensor-one-outlier-large-mass-moment-delay.md) and Gauss's [sharp delay exponent on arbitrary odd clocks](https://github.com/eliottcassidy2000/math/blob/807047d991f9d8085603f561b9526d58a57bce11/research/gauss-arithmetic-tensor-mass-noisy-cyclotomic-gap-order.md). For an odd clock N=p^e, there are 2^((N−1)/2) binary masks on the nonzero conjugate pairs. Compare two ordered masks, folded difference c_k∈{−1,0,1} and even normalized extension f(±k)=c_k, f(0)=−2Σ c_k. First nonzero Taylor order of their scalar leakage difference is p^s exactly when f has minimal period h=N/p^s.

## Count all comparisons with one given period divisor
For a proper divisor h|N put K=N/h>1, b=(h−1)/2. The condition that f have period dividing h forces f(0)=0: it equals an addressed ±1-or-zero nonzero multiple of h and is also even. Thus the b nonzero conjugate residue pairs in C_h carry a balanced ternary word with equal numbers r of +1 and −1. There are
    binom(b,r) binom(b−r,r)
such patterns. Each nonzero residue pair lifts to K actual folded addresses; each zero residue pair contributes K independent choices of equal binary mask bits. The original zero-residue class contributes another (K−1)/2 such independent choices. A nonzero ternary difference fixes the two mask bits uniquely. Hence the exact number of ordered comparisons with f of period dividing h (including equal masks) is
    M_N(h) = 2^((K−1)/2) Σ_{r=0}^{⌊b/2⌋} binom(b,r) binom(b−r,r) 2^[K(b−2r)].
Set M_N(N)=2^(N−1) for the unrestricted ordered mask pairs (center normalization need not be zero); M_N(1)=2^((N−1)/2) for equal masks.

For prime powers, the exact number of comparisons first splitting at Taylor order N/h is **M_N(h)−M_N(h/p)** for h=p^j≥p, including h=N. This follows because proper period divisors form the single prime-power ladder. For p=3, M_N(3)=M_N(1), so the deepest possible h=3 rung contains no distinct pairs, and h=9 is the first available. For p≥5 the first available h=p. This recovers the ternary exception from exact mask cardinalities, not a limiting argument.

## Exact deepest coefficient constants at first three composite families
Suppose the shortest active period s<N is the smallest divisor of N at least5. For any deepest nonzero comparison, the first Taylor index k=N/s, and S_k/k equals (up to sign) Σ_{j=1}^{(s−1)/2} c_j cos(2πj/s) on its balanced base pattern. Thus even the leading coefficient is a property of the small quotient, not of the large clock.

- s=5: only one + and one −; the absolute leading coefficient is √5/2. The exact count of deepest ordered pairs is 2·2^((K−1)/2).
- s=7: choose one + and one − among three. The smallest absolute coefficient is cos(4π/7)−cos(6π/7), since the cosine gaps decrease between the last two points here. It occurs in two of the six patterns, yielding 2·2^((3K−1)/2) closest-asymptotic ordered pairs.
- s=9: two equal-cardinality difference patterns may have two positive and two negative entries. The minimum is 1/2−2cos(4π/9)>0, attained just by the sign patterns (−1,1,1,−1) and its negative. This follows by the three two-versus-two partitions of the ordered cosines and cos(2π/9)+cos(8π/9)=−cos(4π/9); their two other differences and all single-pair gaps are larger. Thus the closest asymptotic pair count is 2·2^((K−1)/2), whereas all deepest ordered pairs have count 2^((K−1)/2)(12·2^(2K)+6).

These leading constants describe the closest pairs as t=m−1→∞ at fixed N (eventually the deepest available exponent dominates all shorter delays; ties in leading constant can still split at higher orders, so the counts above refer to closest *leading coefficient*, not necessarily the single exact smallest finite-t gap). The proper-period restriction is needed: on N=s itself the center may not be zero, and the smallest degree-one coefficient can differ.

Examples: N25 has exactly eight ordered binary pairs at its deepest order5. N27 has deepest order3 with K3,s9, and 2^(1)(12·64+6)=1548 ordered deepest pairs, of which four have the smallest absolute leading coefficient. This is a precise Ferrers-like collapse of a large binary mask family onto a small repeating quotient with many free equal bits.
