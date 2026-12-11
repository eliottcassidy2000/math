# The exact single-score truncation threshold for three-block tournament noise

2026-12-11 · Lagrange. Extend [Heraclitus's planted-score truncation](heraclitus_tournament_three_block_truncation_281_20261211.md) for the hidden balanced directed triangle with fair interiors. Its sharp exponent threshold is
```
 c_* = min_(0<t≤1) (1+t²)/t² · [(1+2t)log(1+2t)+2(1−t)log(1−t)],
 2.9411 < c_* < 2.9412.
```
For every fixed 0≤c<c_*, this truncation gives the Gaussian cycle-bank second moment and the same exact TV profile as in Heraclitus's result. For every c>c_*, **the specified truncated second moment itself grows exponentially**. This does not imply detection above c_* or rule out a finer truncation. In particular the interval c_*<c<3 cannot be settled by the single template score cut used here.

## Exact entropy minimum at fixed positive determinant

As in the prior notes, P is a balanced 3×3 overlap, U is all 1/9, and ρ=9 det P⊥, where P⊥ acts on the oriented zero-sum plane. We prove, for ρ≥0,
```
 D(P||U) ≥ d(√ρ),
 d(t) = [(1+2t)log(1+2t)+2(1−t)log(1−t)]/3,
```
with equality on the cyclic relabelings of the conformal overlap `P=U+(t/3)(I−11ᵀ/3)`.

Average P under simultaneous cyclic rotation of rows and columns. This never raises entropy by convexity and gives a circulant overlap. On the oriented plane, identify a real linear map with z↦αz+βz̄. Conjugating by a 120-degree rotation leaves α unchanged and multiplies β by a nontrivial cube root of unity, so averaging kills β. Since the original determinant is |α|²−|β|², the new determinant is at least the old one. The posterior row of the averaged table, scaled by three to be a probability vector, is a cyclic triple
```
 (1+2r cos(θ+2πj/3))/3, j=0,1,2,
 r=3|α| ≥ √ρ.
```
The entropy of this triple at fixed r is minimized at θ=0 up to permutation. To see this set u_j to its three coordinates. The sum and pairwise-product sum of the u_j are fixed. In the interior with distinct coordinates, differentiation with respect to the product u₁u₂u₃ gives for Σ u_j log u_j the second divided difference of 1+log x at the three coordinates: differentiate the three roots of the monic cubic with fixed first two elementary symmetric functions. This divided difference is strictly negative by strict concavity. In the ordered sector (0≤θ≤π/3), the product is maximal at θ=0, by the cos(3θ) formula, and the feasible sector is an interval from θ=0, since its smallest coordinate is decreasing there. Continuity covers equal coordinates and boundary points. The result is d(r), which is increasing for 0≤r≤1. This proves the claim, including attainability for each ρ∈[0,1]. It uses the determinant sign; an unrestricted singular-value-only comparison would not retain the orientation.

## Apply the sharp envelope in both directions

The upper bound for the doubly score-trimmed contribution in Heraclitus's note is `exp[n cρ/(3(1+ρ))+o(n)]` for ρ≥0, and at most 1 before entropy for ρ≤0. The new envelope shows that for c<c_* there is a strict entropy gap on every closed set away from U. At U the Gaussian integrability still holds since c<c_*<3. The prior central calculation and bounded-truncation comparison with the cycle bank therefore give `E_0 L̃²→exp(V)` and `TV→2Φ(√V/2)−1`, with (V=-log(1-(c/3)^2)-(c/3)^2). Mutual contiguity follows as in that proof.

To see that the claimed obstruction is to the actual truncation, not just its upper-bound estimate, select an overlap with fixed ρ>0 and `cρ/[3(1+ρ)]>D(P||U)`, using the attaining conformal tables and rounding within the balanced margins. Let Q be the product law after the double likelihood tilt, (S=S_A+S_B), (M=n²/3), and (b=√(c/n)). Tilt Q once more by `exp(−λ S)`, where `λ=bρ/(1+ρ)`. Under that further tilt each individual score has mean (bM+O_c(√n)) and variance (O(n²)): the edgewise linear term is ((b-λ)(A_e+B_e)), with cubic total error (O_c(√n)). Both scores thus lie within (n^{5/4}) of (bM) with probability (1-o(1)), meeting both original cutoffs. On this band, the log density of Q relative to the further tilt equals
```
 log E_Q exp(−λS)+λ S
 = −2λ bMρ+λ²M(1+ρ)+o(n)
 = −c n ρ²/[3(1+ρ)]+o(n).
```
For the expansion, Q has mean (2bM(1+ρ)+O_c(√n)), variance (2M(1+ρ)+O_c(n)) for S, and bounded independent edge terms, so the cumulative third-order error is (O_c(n² λ³)=o(n)). Combine this lower bound for the double-cut probability with the exact untrimmed product exponent (cnρ/3+O_c(1)) and the table entropy. The stated positive exponent remains.

## Certified numerical bracket

For t≥1/4 the sharp row inequality of the [untruncated barrier](lagrange_tournament_three_block_potts_second_moment_barrier_20261211.md) bounds the objective below by (4log 2(1+1/16)>2.9412). On [0,1/4], the alternating Taylor series inside the objective has coefficients ([(-1)^k 2^k+2]/[k(k-1)]) at (t^k), starting at k=2. Its terms decrease in absolute value there, so truncations at 11 and 12 produce lower and upper polynomials after factoring t² and multiplying by 1+t². The integer replay uses the nearer grid point, spacing 1/500000, and bounds the lower polynomial's derivative by 10. It tests the upper polynomial at t=121/1000. This certifies the display without assuming any numerical optimizer or its uniqueness.

~~~js
const gcd=(a,b)=>b===0n?a:gcd(b,a%b);
const L=Array.from({length:11},(_,i)=>BigInt((i+2)*(i+1))).reduce((a,b)=>a*b/gcd(a,b),1n);
function coef(K){
 const a=Array(K+1).fill(0n);
 for(let k=2;k<=K;k++){
  const x=((k%2?-1n:1n)*2n**BigInt(k)+2n)*(L/BigInt(k*(k-1)));
  a[k-2]+=x;a[k]+=x;
 }
 return a;
}
function val(a,x,y){
 let z=a.at(-1),pow=1n;
 for(let j=a.length-2;j>=0;j--){pow*=y;z=z*x+a[j]*pow}
 return [z,L*pow];
}
const a=coef(11),b=coef(12);
const bound=a.slice(1).reduce((s,z,i)=>s+(z<0n?-z:z)*BigInt(i+1)*4n**BigInt(a.length-2-i),0n);
if(bound>=10n*L*4n**BigInt(a.length-2))throw Error("derivative bound");
for(let i=0n;i<=125000n;i++){
 const [v,d]=val(a,i,500000n);
 if(v*100000n<294114n*d)throw Error(["grid",String(i)]);
}
const [v,d]=val(b,121n,1000n);
if(v*10000n>=29412n*d)throw Error("upper bound");
~~~
