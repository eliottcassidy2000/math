# Limiting partition function of optimal omission-order banks: a tournament-invertibility tail

Hadamard's [maximal bank / tournament flag dictionary](https://github.com/eliottcassidy2000/math/blob/88ef55bd5689f51cecd0ff72f699862c42dba011/research/hadamard-gilbreath-maximal-order-bank-tournament-flags.md) and Cauchy's [all-width factors](https://github.com/eliottcassidy2000/math/blob/6635a41bda5131a4bd589cdaca04d187f9fb9acf/research/cauchy-gilbreath-all-minimum-positive-omission-order-banks.md) permit an exact distribution over the entire dyadic block, not just the two maximizers.

Let A(N) be the number of minimum full-read relative-parity order banks at width N. For r≥3, choose uniformly among pairs (N, an optimal bank for N) with 2^(r−1)≤N≤2^r−1, and put D_r=2^r−1−N (the binary defect from the Mersenne width). Normalize counts by the maximum M_r=2^(r−1)∏_(j=1)^(r−2)(2^j−1). Write Z_r=Σ A(N)/M_r.

**Theorem.**

1. Z_r converges to a finite constant Z≈2.86666, and D_r converges in total variation to an explicit distribution W(d)/Z on nonnegative integers d. Its first two atoms, d=0 and 1, both have weight 1. Their combined limiting probability is about 69.77%.
2. Let γ=∏_(j≥1)(1−2^(−j))=0.288788095... be the limiting invertibility probability of a random binary square matrix. Then for D with the limiting distribution,
```
P(2^j ≤ D < 2^(j+1)) ~ γ·2^(−j),
P(D ≥ 2^j) ~ 2γ·2^(−j).
```
Conditional on the first missing bit being at the top of a dyadic shell, the lower defect regenerates the original law: D−2^j conditioned on 2^j≤D<2^(j+1) converges in total variation to D itself.
3. The finite partition function approaches its limit from the heavy-tail correction
```
Z_r − Z ~ γ Z (r−1)·2^(1−r).
```
The constant γ is the same binary flag/tournament proportion from Hadamard's exact maximal dictionary. Here it governs the first missing high bit throughout the whole block.

## Infinite product for a named defect

For j≥1 let Q=2^j, e=d mod Q. Define f_j(d) as follows:
- if bit j of d is set, f_j=1/(Q−1);
- otherwise f_j=(Q−1−e)/(Q−1), except when e=Q−1, where replace the zero numerator by 2.

Then W(d)=∏_(j≥1) f_j(d). This is positive and converges for every fixed finite d. After the highest set bit it is the q-Pochhammer tail with numerator 1−(d+1)2^(-j) and denominator 1−2^(-j). The exceptional numerator 2 is the free first even-order register, retained before all other bits are compared.

Indeed, write N=2^r−1−d. A missing bit removes one factor Q−1 of the all-set-bit reference P_r=∏_(j=1)^(r−1)(2^j−1). A present bit contributes its actual residue i=N mod Q=Q−1−e, with the even first-band replacement 2. For all d<2^(r−1) except d=0, A(N)/P_r equals the product of f_j through j=r−1. For d=0 the last Mersenne band instead has M_r/P_r=B/(B−1), where B=2^(r−1). Hence, if U_r(d)=∏_(j<r)f_j(d),
```
Z_r = (1−1/B) Σ_(0≤d<B) U_r(d) + 1/B.
```
The exact weights of the two maximizers are both 1 for all r.

## Summable domination and the rare-bit carrier

There is at most one exceptional numerator in the whole product, so all finite and infinite products for a defect d are bounded by
```
L(d)=2 ∏_(j≥1 with bit j of d set) 1/(2^j−1).
```
This is summable, with sum 4/γ. Moreover its normalized distribution is exactly independent missing bits: bit zero is fair, and bit j≥1 is set with probability 2^(-j). This is a useful dominating Euler product, distinct from the actual law. Dominated convergence proves the partition limit and total variation convergence, with Z=Σ W(d).

## Regeneration at a missing high bit

For d=2^j+e, e<2^j, separate the factors before j, the missing factor 1/(2^j−1), and the remaining infinite tail. For each fixed e,
```
2^j W(2^j+e)
 = [2^j/(2^j−1)] (∏_(l<j) f_l(e))
   ∏_(t≥1) [1−(2^j+e)/(2^(j+t)−1)]
 → W(e) γ.
```
The product tail tends γ by summable convergence of its factors. Each scaled weight is dominated by 2L(e), so the convergence is in l1 on e≥0 if weights outside the shell are set to zero. Summing proves the shell asymptotic; normalizing proves the conditional regeneration. Summing the geometric asymptotic gives the dyadic tail statement.

This also yields a discrete scale oscillation: for fixed 1<c<2, along thresholds c·2^j (rounded upward), the jth shell above the threshold has vanishing relative mass by regeneration, so
```
(c·2^j) P(D ≥ ceil(c·2^j)) → c γ.
```
At the exact dyadic threshold the limit instead is 2γ. The probability mass is concentrated near the start of each macroscopic shell, rather than uniformly spread inside it.

## Finite-size correction

Use B=2^(r−1). For d<B the omitted tail has product T_r(d)=∏_(j≥r)(1−d/(2^j−1)). Uniformly on this range it is bounded below by γ, because every ratio d/(2^j−1) is at most B/2^j. Taylor expansion of the absolutely convergent product gives
```
1/T_r(d) = 1+d/B+O((d²+d)/B²).
```
Here Σ_(j≥r)1/(2^j−1)=1/B+O(B^(-2)). Since U_r=W/T_r, the shell upper bound shows Σ_(d<B)d²W(d)=O(B), while Σ_(d≥B)W(d)=O(1/B). Substituting into the exact Z_r formula yields
```
Z_r−Z = B^(−1) Σ_(d<B) d W(d) + O(1/B).
```
Regeneration also gives Σ_(2^j≤d<2^(j+1))d W(d)→γZ, using d/2^j≤2 and the same l1 bound. The truncated first moment therefore grows as γZ(r−1), proving the stated leading correction. In particular the limiting expected defect is infinite even though the two extremizers jointly carry most probability.

## Numerical replay

The following prefix recursion computes finite partition sums without enumerating individual banks. At r=24 it gives Z_r≈2.8666649338; applying the tail-product bound (or the asymptotic already proved) puts the limit near 2.86666.

```js
let P=new Float64Array([1,1]),out=[];
for(let j=1;j<=23;j++){
 let Q=2**j,den=Q-1,s=0,m=0;
 for(let e=0;e<Q;e++){let v=P[e]*(den-e||2)/den;s+=v;m+=e*v;}
 let Z=s*den/Q+1/Q;
 if(j>=11)out.push({r:j+1,Z});
 if(j===23){console.log({s,m,lowerApprox:s-2*m/Q,upperApprox:s+32/Q});break;}
 let A=new Float64Array(2*Q);
 for(let e=0;e<Q;e++){A[e]=P[e]*(den-e||2)/den;A[e+Q]=P[e]/den}
 P=A;
}
console.log(out);
```

The approximate interval uses 1−T_r≤2d/B and γ>1/4, giving outside-shell mass ≤32/B. The theorem itself is exact and does not rely on floating-point values.

This is the quantitative companion of the reversible tournament flag dictionary: the same invertibility Euler product appears as the limiting rare-high-bit charge in the full distribution. It also gives a Ferrers-style recursive address law and a heavy-tailed dyadic cut. It concerns the parity bank inventory, not the integer overflow or prime adjacency.
