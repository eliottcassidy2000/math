# Tilted CRT coverage: exact tails and the first signed Gaussian correction

This continues the [common-cutoff threshold theorem](https://github.com/eliottcassidy2000/math/blob/19d3d24d30c1fa7bb0a8a64e84304b8621f02d39/research/gilbreath-redundant-collar-loglog-threshold-and-one-hole-tail.md) for the equal-wall 6/12 collars A=1212221 and B=1222121. Condition on the nine named endpoints surviving each prime of the same wheel. These are probability statements about CRT phases, not a distribution theorem for actual consecutive prime runs.

Write h=15 for the holes, q_p=1/(p−9), and λ=Σ_(31<p≤X) q_p. Let D=(D_j) be the small-prime factor-count vector through 31 under the conditioned distribution, and let T_j be the number of factors through X. Write S_A(z)=E_A z^(Σ D_j) and U_A(z)=Σ_j E_A z^(D_j), with analogous definitions for B. Put P_A(R)=Pr_A(min_j T_j≥R) and F_A(R)=1−P_A(R).

**Results.**

* If R/λ→θ>1 then P_A(R)/P_B(R)→S_A(θ)/S_B(θ). This ratio is strictly greater than one and strictly increasing in θ. For example θ=2 gives approximately 1.65816. The degree difference makes it grow linearly as θ→∞ in the limiting ratio function.
* If R/λ→θ∈(0,1), then F_A(R)/F_B(R)→U_A(θ)/U_B(θ), strictly less than one throughout that interval. Extrapolating the ratio function to θ=0 recovers the fixed-redundancy ratio in the cited theorem, not a uniform asymptotic at the endpoint.
* In the Gaussian window (R−λ)/√λ→t, the two limiting probabilities coincide, but the first difference has a definite sign:
```
√λ [P_A(R)−P_B(R)] → (899/1260) φ(t) [1−Φ(t)]^14.
```
Here φ and Φ are the standard normal density and distribution function. No common irrational lattice-continuity correction has to be estimated: the tail law is exactly the same for A and B, so it cancels in the comparison.

This distinguishes common-wheel rarity from the [minimum-product phase count](https://github.com/eliottcassidy2000/math/blob/3f4176633db0f3860cdc9e9389e68548a478fe97/research/gilbreath-robust-cover-phase-polynomials-and-density-reversal.md), where the prime banks themselves differ.

## Exact tail arithmetic

For any fixed h' selected holes, put z=(z_j) and u=Σ(z_j−1). The tail pgf is ∏(1+q_p u), since each large prime can hit at most one marked hole. With λ as above, write it as
```
exp(λu) Ψ_X(u),   Ψ_X(u)=∏_(31<p≤X)(1+q_p u) exp(−q_p u).
```
The product converges locally uniformly, with positive limit for the real u used below. For integer threshold coordinates k_j with k_j/λ→θ_j∈(0,∞), bounded away from one, tilt by z_j=k_j/λ. Write Y_j for independent Poisson(λ) variables *only in the formula below*. For each coordinate choose either the lower event T_j≤k_j when θ_j<1, or the upper event T_j≥k_j when θ_j>1. The joint probability is asymptotic to
```
E[∏ z_j^(D_j)] · Ψ_X(u) · ∏ [ Pr(Y_j=k_j) / (1−min(z_j,z_j^(-1))) ].
```

To prove it, tilt the exact distribution by ∏ z_j^(T_j), then invert the tilt at the integer corner k. The tilted summands are still independent over primes. Their category probabilities are z_j q_p/(1+q_p u); each mean and diagonal variance is k_j+O(1), and the off-diagonal covariance is O(1). The finitely supported tilt of D costs only O(1) in these estimates. The tilted local central limit estimate at k plus any fixed offset is (2π)^(-h'/2) ∏ k_j^(-1/2). For completeness, characteristic inversion proves this directly: each prime's zero category has probability bounded below and each named category has probability comparable to q_p. Expanding the squared modulus against the zero category bounds the product by exp(−cλΣ(1−cos t_j)) on the Fourier cube. Near zero, the centered log characteristic function is the diagonal Gaussian after scaling by √λ, since the third cumulant remainder at scale λ^(-1/2) is O(λ^(-1/2)). This also gives a uniform O(λ^(-h'/2)) bound on the tilted point masses. The inverse tilt weights the signed offsets by factors z_j^(−1) or z_j according to the chosen tail. Dominated summation of the geometric series gives the displayed formula; Stirling converts the corner prefactors to the indicated Poisson masses.

For all-hole success above λ, use the full upper orthant: all shared terms cancel in the ratio, leaving S_A/S_B. Below λ use the one-hole lower tails at k=R−1. An intersection of two failures has rate exp(−2λ I(θ)+o(λ)), where I(x)=x log x−x+1>0 there, while each single failure has rate exp(−λ I(θ)+o(λ)). Bonferroni therefore leaves just the leading sum of the one-hole coefficients, i.e. U_A/U_B.

## The central signed correction

Fix an initial count vector d, which lies in a common fixed box for all X. Compare Pr(Y_tail≥R−d) with Pr(Y_tail≥R), where Y_tail is now the **actual joint tail count vector**, not the independent Poisson comparator. Move the threshold down at one coordinate at a time and telescope. Each unit move contributes a local mass at one coordinate times a conditional survival probability at the others. The first factor is φ(t)/√λ+o(λ^(-1/2)), by the one-dimensional local limit. The second is [1−Φ(t)]^14+o(1), even with the other thresholds shifted a bounded amount.

Indeed, condition first on the particular set of large primes that hit the named coordinate. The remaining primes are independent and have probabilities q_p/(1−q_p) for the other coordinates, while the marked primes supply no other hits. A conditioned set near this threshold contains O(λ) primes, and its total q_p mass is at most O(log λ) (the p ranks dominate consecutive integers). Uniformly over the set, means are λ+O(log λ), diagonal variances λ+O(log λ), and cross covariances O(1). Thus the same bounded-summand central limit theorem holds uniformly, and averaging over the set preserves it. The finite-support small vector gives a sum of d_j unit moves. Subtracting A and B leaves E_A ΣD_j−E_B ΣD_j=899/1260. This argument also explains why the untouched-hole statistic at fixed redundancy is not the statistic at the central threshold.

## Finite sign certificates and exact coefficients

Compute the small-prime polynomials by counting the surviving residue classes at each prime. Canceling the common factors yields the upper-tail ratio N/D, with coefficients in ascending order
```
N=(0,58320,244620,310770,123930,17550,810)
D=(25088,176512,346304,174496,31808,1792).
```
All coefficients of (N−D)/(z−1) are positive. All nonzero coefficients of N′D−ND′ are positive too. Hence the sign and monotonicity are exact on the positive real axis. For the lower-tail ratio, use unnormalized marginal-sum polynomials A_0,B_0 and endpoint-survival normalizers Z_A,Z_B. The coefficients of (A_0 Z_B−B_0 Z_A)/(z−1) are positive, so the lower ratio is strictly below one on (0,1). Its derivative need not be positive there; the sign does not require a stochastic domination claim for the full vector.

```js
const P=[5,7,11,13,17,19,23,29,31];
const mul=(a,b)=>{let z=Array(a.length+b.length-1).fill(0n);
 a.forEach((x,i)=>b.forEach((y,j)=>z[i+j]+=BigInt(x)*BigInt(y)));return z;};
const sum=a=>a.reduce((x,y)=>x+y,0n);
const minus=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0n)-(b[i]??0n));
const der=a=>a.slice(1).map((v,i)=>v*BigInt(i+1));
const div=a=>{let q=[],s=0n;for(let k=a.length-1;k>0;k--){s+=a[k];q.unshift(s);}
 if(s+a[0])throw Error('not divisible');return q;};
function pol(w){
 const E=[0,4];for(const x of w)E.push(E.at(-1)+6*+x);
 const H=Array.from({length:35},(_,i)=>2*i+2).filter(h=>!E.includes(h)&&h%3!==2);
 let T=[1n],U=Array(10).fill(0n),Z=1n;
 for(const p of P){
  const b=Array(16).fill(0n),S=new Set(E.map(x=>x%p));
  for(let r=0;r<p;r++)if(!S.has(r))b[H.filter(x=>x%p===r).length]++;
  while(!b.at(-1))b.pop();T=mul(T,b);Z*=BigInt(p-S.size);
 }
 for(const x of H){let a=[1n];for(const p of P){
  const S=new Set(E.map(x=>x%p)),j=Number(!S.has(x%p));a=mul(a,[p-S.size-j,j]);
 }a.forEach((u,i)=>U[i]+=u);}
 return [T,U,Z];
}
const [A,U,za]=pol("1212221"),[B,V,zb]=pol("1222121");
const sc=(a,b)=>a.map(x=>x*b);
const G=div(minus(sc(A,zb),sc(B,za)));
const H=div(minus(sc(U,zb),sc(V,za)));
const M=minus(mul(der(A),B),mul(A,der(B)));
if([G,H,M].some(x=>x.some(v=>v<0n)||!x.some(v=>v>0n)))throw Error('sign');
if((sum(der(A))*zb-sum(der(B))*za)*1260n!==899n*za*zb)throw Error('central');
if(za!==19712000n||zb!==23760000n||U[0]*zb*76067992n!==V[0]*za*73605375n)throw Error('limits');
```
