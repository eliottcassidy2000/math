# Sharp large-moment constant for the split free-norm chart

For any fixed split prime p≥5 (including 7 and 19), set c=1−1/p. In the [free shared chart](https://github.com/eliottcassidy2000/abstract-structures/blob/8771a1cd9a6878b7c3e9c1eb214d16b31bf75cd0/concepts/pollock-local-vs-global/shared-target-free-norm-all-moments.md), sample h,a,x,y uniformly mod p^k, put V=a(19a²−8ha+h²−xy), and let F_k be its conditional density relative to uniform V with h retained. The sharp constant in the quadratic moment growth is
```
lim_(r→∞) r^(-2) sup_k ||F_k||_r = 4c² / (5e²(log p)²).
```
The optimizing rare region has shared-sum valuation about one fifth of the combined valuation budget, not equal to the discrepancy valuation.

## Uniform cost of a center layer

For uniform u,v mod p^ell the normalized product density at z is c(min(v_p(z),ell)+1)+O(1), uniformly (exact except at zero). Write H=min(v_p(h),k), M=min(v_p(V),k). Centers of valuation t contribute only for t≤M; write a=p^t u with u a unit. The demanded product is 19p^(2t)u²−8hp^t u+h²−(V/p^t)/u modulo p^(k−t). Multiplying by u gives an integral polynomial of degree at most three. Its least coefficient valuation, truncated at k−t, is
```
min(2t+v_p(19), H+t, 2H, M−t)
  = min(2t,2H,M−t) + O(1).
```
The term M−t already handles the precision ceiling.

A primitive polynomial of degree at most d has uniformly bounded average surplus valuation on units. Indeed, if more than d different residues mod p^j have roots mod p^s for j=ceil(s/d), choose d+1 such evaluations and interpolate. Each denominator has valuation at most d(j−1)<s. Every polynomial coefficient would be divisible by p, a contradiction. Therefore the valuation tail is O_p(p^(−s/d)), including upon conditioning u to be a unit. Apply this to the product polynomial after stripping its least coefficient valuation (or stop if the valuation is already truncated at precision). Averaging over units now gives a product density c min(2t,2H,M−t)+O_p(1). The center layer probability c p^(-t) cancels the output-density factor p^t. The zero center when V=0 adds at most one. Consequently, uniformly in k,h,V,
```
F_k(h,V)=c² sum_(0≤t≤M) min(2t,2H,M−t) + O_p(M+1).
```

## Optimizing under the geometric valuation cost

The sum differs by O(M+1) from its integral, which is M²/3 for H≥M/3, and 2MH−3H² for H≤M/3. Set L=H+M. The largest integral is L²/5, attained at H=L/5, M=4L/5: in the capped regime it is 2LH−5H², and in the uncapped regime it is at most 3L²/16. The independent truncated valuations cost p^(−L) up to a constant for an exact pair, with at most L+1 pairs at each level.

For the upper asymptotic, for any ε>0 use F_k≤(c²/5+ε)L²+O_(ε,p)(1) and dominate the L moment by the mass envelope (L+1)p^(−L); Stirling gives limsup ||L²||_r/r²≤(2/(e log p))² uniformly in k. For the lower asymptotic choose L nearest 2r/log p, split it at H nearest L/5, and take k>L. The exact valuation box has uniform target measure c²p^(−L), and every point in it has F_k≥c²L²/5−O_p(L+1). Its contribution gives the matching constant. This is a sharp high-moment claim for sampled marks, not an exact-height representation theorem.
