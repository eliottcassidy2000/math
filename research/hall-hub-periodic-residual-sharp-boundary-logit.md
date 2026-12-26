# Sharp positive residual tariff for periodic Hall-hub words

2026-12-26. Refine the [universal positive linear residual](https://github.com/eliottcassidy2000/each-problem/commit/1a73612b1762aa19d17b54e0e7f5e8b605592bf3). Its coefficient delta is an exact marked run-boundary energy, and has a sharp global minimum at every period length.

Let B be a nonconstant binary circular word of length L. Let h_d be half its Hamming distance to its d-shift. Write c=h_1, the number of circular runs of ones, so there are 2c consecutive constant runs with positive lengths g_1,...,g_(2c) summing to L. The previous Hall-hub identity gives
```
delta = c - (1/2) sum_(d>=0) 2^-d h_d.
```

**Theorem.** At fixed number c of circular one-runs,
```
delta >= 2c/(1+2^(L/(2c))),
```
with equality iff all 2c run lengths are equal, so equality occurs exactly when 2c divides L and that common-length alternating-run word is used. This replaces an exponentially weaker bound on each period. Across all nonconstant words of a fixed L>=2 the exact minimum is
```
u=2^(-floor(L/2)), v=2^(-ceil(L/2))
delta_min(L)=(u+v-2uv)/(1-uv).
```
Its only minimizers are one contiguous circular run of ones and one run of zeroes, with lengths as balanced as possible. In particular for even L, delta_min=2/(1+2^(L/2)). This is a theorem about the residual in this exact grammar, not a general bound on ordinary tournament Hamilton counts.

## 1. Boundary charges and the logit identity

Extend the bits periodically and let Delta_i=b_i−b_(i−1), a signed mark at each run boundary and zero elsewhere. Put A_k=sum_i Delta_i Delta_(i+k), with sum over one period. The telescoped difference identity gives
```
h_d=(1/2) sum_i (b_(i+d)-b_i)^2
   =d c + sum_(1<=k<d)(d-k) A_k.
```
Indeed A_0=2c and the triangular overlap counts each off-diagonal lag d-k times. Summing with geometric weights, sum_d d2^-d=2 implies
```
delta = -sum_(k>=1) 2^-k A_k.
```
All interchanges are legitimate by absolute convergence at fixed period (even for d>L, the telescoping identity still holds with periodic coordinates).

Starting at boundary i, subsequent nonzero Delta signs alternate. Set u_i=2^-g_i and define a positive continuation charge
```
e_i=u_i-u_i u_(i+1)+u_i u_(i+1) u_(i+2)-...,
e_i=u_i (1-e_(i+1)).
```
The first alternating-series term is positive, and the decreasing positive products show 0<e_i<u_i<=1/2. The boundary-energy formula above is exactly delta=sum_i e_i. The cyclic product of the recurrence gives
```
product_i [e_i/(1-e_i)] = product_i u_i = 2^-L.
```
In contrast to a Hamming triangle bound, this product preserves the actual signed continuation at every boundary.

The logit function log(x/(1−x)) is strictly concave on (0,1/2): its second derivative is (2x−1)/(x²(1−x)²). Jensen on the 2c charges therefore gives
```
log((delta/(2c))/(1−delta/(2c))) >= -L log 2/(2c).
```
Rearrange to obtain the stated bound. Strict equality requires all e_i equal, hence all u_i and g_i equal by the recurrence; conversely equal lengths give e=u/(1+u) directly. The earlier upper bound 2c/3 is attained when all run lengths are one, compatible with this lower bound at L=2c.

## 2. Global exact minimum and scale

For c=1 there are just two runs of lengths k,L−k. Solving e_1=u(1-e_2), e_2=v(1-e_1) gives delta=(u+v−2uv)/(1−uv). The product uv=2^-L is fixed, so minimizing the sum u+v forces the two run lengths to differ by at most one. This gives the claimed formula.

If c>=2, necessarily L>=4. The new bound gives delta>=4/(1+2^(L/4)), since the numerator grows and the denominator decreases with c. Meanwhile the balanced one-run candidate is <=2·2^(-floor(L/2)). The former strictly exceeds the latter for L>=4 (as 2^(L/4)<=2^floor(L/2) and 2^floor(L/2)>1). Thus no multi-run word can attain the global minimum. Exactly L circular words minimize for even L and 2L for odd L, corresponding to the chosen start and the choice of which run is longer.

A nonconstant periodic Hall-hub suffix with base core ordinary count H_R therefore has a positive linear residual >=H_R delta_min(L) times the number of periods (after its leading term and constant are separated as in the prior proof). For any prescribed number of runs the stronger fixed-c bound applies. Even an exponentially small residual in the period length is still a genuinely linear-in-repetitions correction; the leading-power question and absolute saturation remain separate.

The identity for delta and the sharp bounds were also checked for all 16,356 nonconstant words of periods 2 through 13, with the same equality counts. The proof itself is exact at all lengths.

## Archive connections

- [Periodic residual and period filter](https://github.com/eliottcassidy2000/each-problem/commit/1a73612b1762aa19d17b54e0e7f5e8b605592bf3): triangular autocorrelation bound is replaced by signed boundary charges and their cyclic product.
- [Carry placements](https://github.com/eliottcassidy2000/math/blob/aaf3069d0395dcb4ecfa79110681db705ff2b68a/research/chan-pak-carry-placements.md) and [literal theta arithmetic runs](https://github.com/eliottcassidy2000/math/blob/aaf3069d0395dcb4ecfa79110681db705ff2b68a/research/gilbreath-dyadic-theta-parallel-repair-arithmetic-runs.md): marked adjacent and longer carry boundaries remain separate.
- [Rule 30 cyclic lag observer](https://github.com/eliottcassidy2000/math/blob/aaf3069d0395dcb4ecfa79110681db705ff2b68a/05-knowledge/results/kaczynski_rule30_fixed_lag_ratio32_unique_bank_24_20261211.md): the geometric autocorrelation now prices literal alternating boundary signs, not just circular density.
- [Rooted Hall-hub grammar](https://github.com/eliottcassidy2000/math/commit/f89358d4c65b29fbb1f4864204cb6f94b2803abe): the residual mechanism uses the full fixed-pair-distance quadratic term and cannot be read from the center count alone.

Exact fixed-c optimization when 2c does not divide L remains a separate discrete arrangement question. This result does not establish an absolute Chan–Pak selector.
