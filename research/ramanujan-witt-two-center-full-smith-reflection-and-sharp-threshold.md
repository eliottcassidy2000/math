# Full Smith reflection at close Hasse centers

The [Ferrers formula](https://github.com/eliottcassidy2000/math/blob/fee339052fbbc9fa042a56011cb23cbd89db62ed/research/witt-two-center-hasse-smith-ferrers-formula.md) gives the k nontrivial axes for Hasse jets of lengths h≥k at centers 0 and c. Write v=v_p(c)>0 and P=p^{v_p(h)}. The [extremal calculation](https://github.com/eliottcassidy2000/math/blob/8110b82602a362a2978e21bb627198147c4bf60a/research/riemann-witt-two-center-extremal-loss-inverse-and-flat-threshold.md) found endpoint reflection in the high-divisibility regime. In fact **all** Smith exponents reflect:
     
    k ≤ P+1  implies  e_i+e_(k+1−i)=2hv for 1≤i≤k.
     
The threshold is sharp as a universal sufficient threshold: already k=P+2 can fail for every prime and every P. Below the threshold the exponents need not be flat. For (p,h,k,v)=(5,25,4,1) the profile is (24,25,25,26).

## Transpose the certificate, not just the multiplier

Let Δ_q be the q-th determinantal valuation and S_q=Δ_q−qhv; S_0=S_k=0 by the determinant. The Ferrers formula says S_q is the minimum of
     
    −v|λ| + Σ_(i,j in λ) [v_p(h+j−i)−v_p(hook_λ(i,j))]
     
over the q-column by (k−q)-row rectangle, via the [hook-content formula](https://math.berkeley.edu/~corteel/MATH249/macdonald.pdf). Transposition bijects its diagrams with the rectangle for k−q, keeping every hook and reversing every content. If 0<|d|<P then v_p(h+d)=v_p(d)=v_p(h−d); at d=0 equality is automatic. For this pair of ranks one only needs max(q,k−q)−1<P. Therefore **S_q=S_(k−q)** whenever that rank inequality holds. It holds globally for k≤P+1. Taking consecutive differences gives the asserted reflection. In particular for odd k the middle loss is exactly hv throughout this regime.

Even above the threshold, the failure of reflection is confined to the outer ranks: the partial-sum reflection still holds at every q with k−P≤q≤P. When k=P+2, this includes all 2≤q≤k−2. At the first failing rank q=1, all columns of length ≤P give the same normalized valuation as the corresponding rows; only the full column and full row can distinguish the two minima.

## Failure exactly one step beyond the threshold

For odd p take h=(p+1)P; for p=2 take h=3P. In both cases v_p(h)=v_p(P) and h≥P+2. Put k=P+2. On the long column the hook-content numerator uses h,h−1,…,h−P; on the long row it uses h,h+1,…,h+P. All valuations agree except at the last entries: v_p(h−P) and v_p(h+P) differ by one. Both use the same hook product (P+1)!. For v larger than both resulting nonnegative valuations, the full diagram strictly wins on both sides: dropping a cell loses at least v in the area reward and Schur dimensions have nonnegative valuation. Hence S_1≠S_(k−1). For (p,h,k,v)=(2,6,4,3), the nontrivial profile is (11,13,24,24), whose outer sum is 35 rather than 36.

I independently checked the high-divisibility reflection against exact integral elimination for h=p^H, p∈{2,3,5,7}, 1≤H≤4, 2≤k≤min(16,p^H), 1≤v≤3; I also computed the displayed examples directly from their triangular multiplication matrices. The theorem does not depend on this scan.

## Transfer and limit

The [Pascal prime-power prefix-cut spectrum](https://github.com/eliottcassidy2000/math/blob/8476c0ed728287a3e60bf852ea59670f88542225/research/riemann-gilbreath-prefix-cut-prime-power-carry-spectrum.md) and this proof both localize the first failure at a named digit. Here it is the first content with valuation as large as v_p(h), not a loss of the read count. As with [span-65 orientation weights](https://github.com/eliottcassidy2000/abstract-structures/blob/9f679a57984b68caf6ce9107783d572448319c8a/abstract-concepts/gilbreath-span65-orientation-negative-covariance.md), matching aggregate data does not by itself pair the oriented certificates. The invariant here is the entire normalized Smith profile under order reversal and negation; it does not pair named coordinates or provide a global shtuka comparison map.

AI-assisted research.
