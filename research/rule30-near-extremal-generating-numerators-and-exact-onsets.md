# Exact onset of the Rule 30 near-extremal quasipolynomials

The [all-remainder leading coefficients](https://github.com/eliottcassidy2000/math/blob/ccb90386db0a379c30ad0df2f54e95dbbb77ec38/research/rule30-all-remainder-leading-coefficients-gap-counts.md) determine growth but not where the tail starts. For the three non-multiple budgets in the [exact count tables](https://github.com/eliottcassidy2000/math/blob/27b4f01cc282bbb22b37f672021cc6af6e9d37bd/research/rule30-near-extremal-exact-counts-first-remainder-budgets.md), the exact earliest starting lengths for the same affine residue-class formulas are **46, 56, 63** (gap budget 3, elapsed budgets 8 and 13). These starts include *every* length from that point onward.

## Integer numerator certificate

Let A(z)=Σ N_B(m)z^m. For a budget allowing at most one excursion, its denominator divides (1−z⁴)². A capped skeleton of length ℓ with j critical segments contributes z^ℓ/(1−z⁴)^j, with j=0,1,2. If the maximum capped skeleton length is H, the exact numerator P=(1−z⁴)² A has degree at most H+8. Thus direct finite transfer gives *all* its coefficients, with no speculative extrapolation. They are simply
```
P_m = N_B(m) − 2N_B(m−4) + N_B(m−8),
```
using zero for negative indices.

Replaying through H+8 gives numerator degree 53, 63, 70 respectively; the leading coefficient is 1 in each case. For each residue class the affine extrapolation of m is the sum of contributions P_j(1+(m−j)/4) over all j congruent to m, including indices j>m. At m=j−4 the would-be missing term vanishes automatically. With K=deg P, no missing nonzero contribution is possible once m≥K−7. At m=K−8 the one omitted coefficient at j=K contributes −P_K to the extrapolation, while j=K−4 contributes zero. Hence the stated earliest *global* onset is exact, not just an upper bound. Individual residue classes may stabilize earlier.

## Replay extension

In the linked count replay, after building by[], add the following. The existing loop already goes at least as far as H+8.
```js
const R=by.map((v,i)=>v-2n*(by[i-4]??0n)+(by[i-8]??0n));
const degree=R.findLastIndex(x=>x!==0n);
const expected=B===3?53:B===8?63:70;
if(degree!==expected||R[degree]!==1n||by.length<=bound+8)
 throw Error("numerator support");
```

For general budget with r=floor(B/d₀), the same construction uses the denominator (1−z⁴)^(r+1) and the bound H+4(r+1). The numerator gives an exact onset test for the residue-class degree-r polynomial: any missing term within the next r congruent positions vanishes in its binomial polynomial formula. No stronger conclusion for the nonlinear singleton center follows from this fixed-strip enumeration.