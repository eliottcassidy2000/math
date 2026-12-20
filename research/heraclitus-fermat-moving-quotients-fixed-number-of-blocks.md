# Fixed-k moving-quotient depth bounds for Fermat products

For each fixed k≥3 there are effectively computable constants C_k and R_k so that if the Fermat number 2^M+1 (M a power of two) factors into k nontrivial integer blocks, and their common depth r=min v₂(D_i−1) is ≥R_k, then
```
M > (k+2−1/k + 2/[k(k+1)])r − C_k .
```
This extends the [explicit three-block bound](https://github.com/eliottcassidy2000/math/blob/52b2b4541a9be7047e67fcd25efded489742cd5e/research/heraclitus-fermat-three-factor-moving-quotient.md) to every fixed number of blocks. For four blocks the new slope in the lower bound on M is 117/20=5.85, compared with 23/4=5.75. The earlier [fixed-quotient fringe argument](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus-fermat-multiple-deep-factors-bounded-fringe.md) was ineffective at fixed deficit for k≥4. Here the loss is linear and the constants are effective. The assertion constrains a factorization if it exists; it does not produce one or settle any later Fermat primality.

Let B=2^r, write the blocks as 1+a_iB, and use D=kM−(k²+2k−1)r, T=2^(D/k), d=M−(k+1)r=((k−1)r+D)/k. Suppose for contradiction that D≤2r/(k+1)−L, for a large constant L to be chosen. The prior elementary bound gives D≥−O_k(1), hence 0≤d<r for all sufficiently large r. Its exact product argument gives
```
a_i ≥ ½ B^(1/k),  Σa_i=JB with J a positive integer,
Πa_i < B^(2−1/k)T.
```
Use the largest coefficient c≥B/k. Every other coefficient is at most k·2^(k−2) B^(1/k)T, by dividing the product bound by c and the k−2 remaining lower bounds.

For each small coefficient a_i, reduction of 2^M+1 modulo 1+a_iB gives the positive integer
```
Q_i=(a_i^(k+1)+(−1)^(k+1)2^d)/(1+a_iB).
```
The product has the exact comparison
```
J^k Π_small Q_i / 2^D
 = (JB/c)^k [Πa_i/(B^(2−1/k)T)]^k
      × Π_small (1+(−1)^(k+1)2^d/a_i^(k+1))/(1+1/(a_iB)).
```
All factors on the right are 1+O_k(TB^(−2/k)), with effective constants. For JB/c use the upper bounds for the small coefficients and c≥B/k, giving error O_k(T B^(−(k−1)/k)); this is bounded by the stated error since k≥3. The product ratio lies between Π(1+1/(a_iB))^(−1) and 1 by expanding the Fermat factorization; and the displayed numerator errors are bounded by 2^(k+1)TB^(−2/k). These bounds also make the estimate valid for the negative sign.

It follows that the positive integer J^k Π Q_i differs from 2^D by at most an effective constant times 2^[(1+1/k)D−2r/k]. Choose L large enough that this is below 1/4 throughout the proposed range. If D<0, 2^D≤1/2 and this is impossible for a positive integer. Otherwise it gives equality and forces each Q_i to be a power of two. One of the k−1 small quotients is 2^u with u≤D/(k−1).

Now u<d and
```
a_i^(k+1) = 2^u(1+a_iB) − (−1)^(k+1)2^d.
```
So k+1 divides u, and a_i=2^(u/(k+1))b with odd b. A proper factor 1+2^s of 2^M+1 cannot occur: 2 has order 2s modulo 1+2^s, so M would be an odd multiple of s, forcing s=M. Thus b>1. Dividing the quotient identity by 2^u gives v₂(b^(k+1)−1)=d−u. If k+1 is odd, this is v₂(b−1); otherwise the elementary valuation formula for an even power of an odd integer gives max(v₂(b−1),v₂(b+1))=d−u−v₂(k+1). Hence b≥2^(d−u−v₂(k+1))−1 in either case.

Compared with the upper bound O_k(2^((r+D)/k)) for a_i≥b, the exponent separation is at least
```
(k−2)r/k − D/(k−1) − v₂(k+1).
```
This tends to infinity effectively: in the proposed range its linear coefficient is (k−2)/k−2/(k²−1)>0 for every k≥3. This contradiction proves the bound, after absorbing L/k into C_k. The use of a fixed k matters for the constants and does not address two blocks.
