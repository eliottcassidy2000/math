# Sharp entropy bound for shifted square-modulus variance

2026-12-12 · Littlewood

For any finite bank of distinct bases m and arbitrary single cyclic intervals modulo m², write d_m=w_m/m² for their relative widths. Let C be the untrimmed number of hits at a Haar random profinite integer, M=Σ_m d_m, and H=Σ_m d_m log(1/d_m) (zero-width terms are zero). Then, with an absolute implied constant,
```
Var C ≤ (6/π²) H + O(M).
```
The leading coefficient **6/π² is sharp**, even for aligned intervals all at one common width. [Euclid's exponent boxes](https://github.com/eliottcassidy2000/math/commit/b3d176e7c741643cf968a360f02c79ccae6440f1) give H=M log(4R²) and Var C=(12/π²)M log R+O(M), exactly matching the upper coefficient. This complements the [higher-power linear bound](https://github.com/eliottcassidy2000/math/commit/c8cc3cca8523174b4c361a7f528f43bfbe30981e) and the [near-zero square proof](https://github.com/1337isnot1337/solved-conjectures/blob/main/results/erdos-676-square-density/proof.md). It does not resolve arbitrary shifted squares from width divergence alone.

## Gcd fibers give two simultaneous cutoffs

For m<l write m=gu, l=gv with gcd(u,v)=1, u<v, and G=g². Every residue class modulo G sees a fixed quotient of w_m/G or one additional point of the interval. Those additional points form a cyclic interval I in the G-residue circle of relative width x={w_m/G}; similarly let J have relative width y={w_l/G}. Conditional on the common G-residue, the two events are independent by CRT on u² and v². Subtracting the constant quotient terms gives
```
Cov(A_m,A_l) = (|I∩J|/G − xy)/(u²v²).
```
This formula retains arbitrary shifts; the covariance can be negative. The numerator in absolute value is at most x, since both terms lie in [0,x], and is at most 1/4 by Cauchy–Schwarz for centered interval indicators. Since x≤w_m/G=d_m u², we get
```
|Cov(A_m,A_l)| ≤ min(d_m,1/(4u²))/v².
```
Crucially d_m is attached to the **smaller base**; no global uniform-width assumption or compatibility of the shifted intervals is required.

Fix m and write d=d_m>0. Each coprime u<v determines at most one l=m v/u, so dropping the divisibility condition only costs an upper bound. For v≤d^(−1/2) sum d/v² over the φ(v) possible u's. The standard totient sum is
```
Σ_(2≤v≤Y) φ(v)/v² = (1/ζ(2)) log Y + O(1),
```
by writing φ(v)=v Σ_(a|v) μ(a)/a and summing the harmonic series. This part is d log(1/d)/(2ζ(2))+O(d). For v>d^(−1/2), sum the minimum over all u≥1; it is O(√d) by cutting at u=d^(−1/2). Summing 1/v² over the remaining v then costs O(d). This argument also works for d close to one by enlarging the absolute remainder. Add the diagonal ≤M and double the unordered pairs. In fact the same off-diagonal estimate bounds the sum of absolute covariances. Equal densities have H=M log(1/d), and in general Jensen gives H≤M log(B/M) for B nonzero widths.

## Consequence when the entropy grows slowly

Consider an infinite bank with the usual activation n≥a₀m² (fixed a₀≥1), and an arbitrary translated cyclic interval for every m. On a finite bank put W=Σ_m w_m. Counting compatible residue classes over [1,X] rather than Haar gives
```
E_(n≤X) (C−M)^2 ≤ (6/π²)H + O(M+(a₀+1)W²/X).
```
Indeed each pair has at most w_m w_l compatible classes, each costing at most one extra endpoint hit above its main term. Ignoring activation only raises that pair upper bound. The mean is at least M−(a₀+1)W/X from the number of omitted early layers and the single endpoint error per residue. This accounts for the shift from the unactivated Haar variance.

In particular let M(Y),H(Y) be the mean and entropy for m≤Y. If M(Y)→∞ and H(Y)=o(M(Y)²), then for each fixed k the integers with at least k activated hits have natural density one, with arbitrary shifts. Take Y=X^(1/6), giving W≤Y²M and a negligible endpoint term relative to M², and apply Chebyshev. The same proof permits arbitrary finite subbanks tending to infinite mean with entropy negligible relative to mean squared, since each fixed subbank has a finite common period and its activation eventually changes no density. This condition is sufficient, not claimed necessary. In particular it is not the unrestricted Erdős #25 problem.

## Exact covariance replay

This checks the centered CRT identity by counting an entire common period for 2,880 shifted pairs, including 357 negative covariances, and tests both simultaneous bounds using integers.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
let seed=20261212;const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>9)%n;};
let pairs=0,negative=0;
for(let m=2;m<=16;m++)for(let l=m+1;l<=21;l++)for(let j=0;j<16;j++){
 const p=m*m,q=l*l,g=gcd(m,l),G=g*g,L=p*q/G,u=m/g,v=l/g;
 const a=rnd(p),b=rnd(q),w=rnd(p+1),z=rnd(q+1);
 let rr=w%G,ss=z%G,inter=0;
 for(let i=0;i<G;i++)inter+=+(((i-a+G*((a/G)|0)+G)%G)<rr&&((i-b+G*((b/G)|0)+G)%G)<ss);
 let both=0;
 for(let i=0;i<L;i++)if((i%p-a+p)%p<w&&(i%q-b+q)%q<z)both++;
 const num=both*G-w*z;
 if(num!==inter*G-rr*ss)throw Error("covariance");
 if(Math.abs(num)*v*v>w*q||4*Math.abs(num)>G*G)throw Error("pair bounds");
 if(num<0)negative++;pairs++;
}
console.log({pairs,negative});
```
