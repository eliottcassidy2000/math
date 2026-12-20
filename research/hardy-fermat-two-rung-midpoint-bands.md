# Even two Fermat rungs cannot share an integer primitive trace at fixed depth

[Heraclitus's three-rung argument](https://github.com/eliottcassidy2000/math/blob/3eb1f7e142aae6a7b63ad516ce27706f5e33209e/research/heraclitus-fermat-three-rung-trace-height-obstruction.md) uses a square-gap comparison. For actual Fermat constants, elementary factor-midpoint bands already exclude **two** distinct rungs. This applies even when one or both factor pairs are trivial.

Write D=2^(2^n) and F_n=D+1. For any integers Y,V with Y²−V²=F_n, let y=|Y| and v=|V|. Then y>v, so a=y−v and b=y+v are positive integer factors. Their sum is at most F_n+1 because (a−1)(b−1)≥0, and their geometric mean is √F_n. Hence
```
√(D+1) ≤ |Y| ≤ (D+2)/2.
```
On any strictly later rung the parameter is at least D², so its lower bound is √(D²+1)>D≥(D+2)/2 (D≥2). The bands are disjoint, without any condition on the square roots beyond integrality. The result even separates absolute midpoints across different marked depths.

For the primitive test at one common depth r, let Z=2^(2r−2) and D_r=2^(2^n−2r), with 2r≤2^n. If X²=Z q²+q−D_r, then completing the square gives
```
(2Zq+1)² − (2^r X)² = 1+4Z D_r = F_n.
```
The midpoint 2Zq+1 is the same function of q on every rung at that depth, so no integer q passes the exact square test for two rungs. This upgrades the [common-trace sieve bound](https://github.com/eliottcassidy2000/math/blob/8f214d83/research/cauchy-fermat-common-trace-uniform-order-weight.md) for exact common traces, not for its modular relaxation. If q is compared across depths, the affine functions differ; the argument then only excludes equality of the resulting absolute midpoints, not equality of q. It does not produce any factor or settle whether there are exactly five Fermat primes.
