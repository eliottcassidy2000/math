# The mirror-square correction reads the address backward

The [one-apex mirror recurrence](https://github.com/eliottcassidy2000/math/blob/ce244cf2e72eddfb26e461476382b4fd82dedece/research/chan-pak-one-apex-mirror-deficit-square-root-carry.md) writes the integer deficit as D(x)=floor(x²/2)+E(x), where E(2u)=E(u)−(u mod 2) and E(2u+1)=E(u)+u+1. The first-order correction retains a second, reversed binary address.

For 0≤x<2^r write x=Σ b_i 2^i and put ρ_r(x)=Σ b_i 2^(−i−1), the reversal of the r bits divided by 2^r. The exact formula is
```
E(x) = x ρ_r(x)
       + Σ_i b_i (1−{x/2^(i+1)})
       − Σ_i (1−b_i)b_(i+1),
```
where b_r=0 and braces are fractional part. In particular |E(x)−xρ_r(x)|≤r, uniformly. This follows by unrolling E one bit at a time: at bit i, the odd branch adds floor(x/2^(i+1))+1 and the even branch subtracts the next bit. This is the same actual integer deficit, not a fitted correction.

For a uniform r-bit x put U_r=x/2^r. The pair (U_r,ρ_r(x)) converges jointly to two independent uniform variables U,V. In fact the first floor(r/2) bits of the two coordinates are disjoint sets of independent bits. Couple each to a fresh uniform variable with those bits and independently random tails: both coordinate errors are at most 2^(-floor(r/2)). It follows that
```
(D(x)/4^r, E(x)/2^r)  ⇒  (U²/2, U V).
```
The coupling has uniform error O(2^(-floor(r/2))+r/2^r). The limiting correction has distribution function z(1−log z) for 0<z<1 by integrating min(1,z/u) in u, while conditionally at forward address U=u the correction is uniform on [0,u].

The limiting correction is therefore not a deterministic function of the coarse height. More concretely, at any fixed limiting forward address u in [0,1], the set of attainable limits of the correction is exactly [0,u]. To achieve any choice, fix increasingly many leading bits of x from u and increasingly many trailing bits from the desired V in reverse order, keeping the two windows disjoint. Conversely the uniform error formula forces every limit to lie in this interval. Dyadic endpoints can use either expansion giving the intended limit (all ones for 1).

So the forward address gives the quadratic height but the backward address gives its order-2^r fluctuation. This is exact within the mirror family, not a proof of odd-value coverage.
