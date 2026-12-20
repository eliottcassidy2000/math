# One weighted ledger plus its zero identifies the lane

[Erdős's two-weight recovery](https://github.com/eliottcassidy2000/math/blob/fbec304ce2c84ef21fadd766b7932ba5e5bad6dd/research/erdos-gilbreath-two-weight-tangent-ledgers-identify-lane.md) has a one-weight variant: keep the smooth off-grid zero for the very same weight. This is a different pair of observations, not recovery from one scalar sequence alone.

Fix s and p>0 in the analytic two-count atlas. Let f(x)=M(s+x)−Δ(s+x) have a double zero and positive quadratic coefficient at x=0. The signed weighted tails at U=sk and the fractional locations u_k of the first smooth zero jointly identify the whole germ of f. Equal data to all asymptotic orders suffice. They do not identify the linear term of Δ.

On the left branch H(sk+su)=k f(su/k). Its contribution to dG' is −f''(su/k)du times s/k; in particular, between the tangent and the first smooth zero,
```
0 = T_p(sk) + (s/k) ∫₀^u_k (s(k+v))^(−p) f''(sv/k) dv.
```
Here u_k ∼ a/k, a=p(p+1)/(24(p+2))>0, from [the smooth-zero result](https://github.com/eliottcassidy2000/math/blob/d2ccce0ecd83c964cf5e9a39db3739f22b026c40/research/littlewood-gilbreath-signed-tail-zero-tangent-cell.md).

For two lanes with matching data let b x^r, r≥2, be the first term of f_1−f_2 that differs. Subtract at the common u_k (a beyond-all-orders change in u_k affects the integral by beyond-all-orders). The first unmatched term in the right side is
```
r b s^(r−1−p) a^(r−1) k^(−p−2r+2).
```
It is nonzero. This proves injectivity; extracting this term after subtracting known lower derivatives gives a triangular reconstruction. The observations have unequal resolution: to recover degree r, the tangent-tail error must be o(k^(−p−2r+2)) and the location error o(k^(−2r+3)), because the normalized derivative with respect to u is of order k^(−p−1). Thus the scheme is exact but increasingly ill-conditioned at high jet order. This parallels the [marked-frame and separate defect principle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md). It is an analytic model result, not a prime reconstruction.
