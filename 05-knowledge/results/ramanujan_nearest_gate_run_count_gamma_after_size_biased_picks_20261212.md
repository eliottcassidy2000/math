# After sampling giant gate runs, the remaining run-count scale is gamma

2026-12-12 · Ramanujan. The [size-biased gate partition](ramanujan_nearest_gate_runs_poisson_dirichlet_catalan_20261212.md) gives giant run fractions and [the count-conditioned area law](nemenyi_nearest_gate_run_count_conditional_area_erfc_20261212.md) uses a separate run-count statistic. Their coupling has a simple form. Let C be the limit of J/√k, where J is the sign-run count of the nearest gate at tournament order 2k. Sample r distinct gate runs successively by size as before, and let x_1,…,x_r be their limiting fractions of the whole completion. Write y=1−Σ x_i for the remaining mass. Then

    C²/y  |  (x_1,…,x_r)   ∼ Gamma((r+1)/2, rate 1).

Equivalently the rescaled count C/√y is independent of the observed fractions. In particular after one uniform slot, whose run fraction V has the arcsine law, C=√(1−V)·R with R independent Rayleigh of density 2t e^(−t²). This is for a uniform source and its nearest completion, not the bit-retention retraction or a uniform completion chosen directly.

## Exact joint ballot calculation

Let B(z)=Σ_(l≥1) Cat_l z^l. Use the even-height marked source with 2^(2k−1) possibilities. For positive ordered picks l_i, let s_i=Σ_(a≤i) l_a, s_0=0, and N=k−s_r. For admissible odd j≥r the exact joint probability is

    P(J=j, L_i=l_i for i≤r) =
      (2k/2^(2k−1)) (j−1)_(r−1)
      · ∏_(i=1)^r [l_i Cat_(l_i)/(k−s_(i−1))]
      · [z^N] B(z)^(j−r).

Here (j−1)_(r−1) is a falling factorial. The boundary count contributes 2k/j, placing the r distinct selected runs contributes (j)_r, and the l_i/(k−s_(i−1)) factors are the successive sampling probabilities. The formula also has the right zero-run remainder convention: B^0=1.

For j/√k→c>0 and l_i/k→x_i>0 with y>0, Lagrange inversion gives [z^N] B^u=(u/N) binom(2N,N−u) for u=j−r>0. Stirling in the central binomial regime then makes this coefficient asymptotic to 4^N u exp(−u²/N)/(√π N^(3/2)). Multiply by Cat_(l_i)∼4^(l_i)/(√π l_i^(3/2)). Taking account of the mesh 2/√k in the odd j coordinate, the joint limiting density with respect to dc dx_1…dx_r is

    2 c^r exp(−c²/y) / (π^((r+1)/2) y^(3/2))
      · ∏_(i=1)^r [x_i^(−1/2)/(1−Σ_(a<i)x_a)].

The local estimate is uniform on compact interior sets. Dividing by the size-biased pick density from the Catalan partition note gives

    f(c | x_1,…,x_r) =
       2 c^r exp(−c²/y) / [Γ((r+1)/2) y^((r+1)/2)],   c>0.

This integrates to one for every interior vector x; the marginal pick density also integrates to one. Thus the compact local estimate identifies the full limit with no loss of mass on the boundary. The class law follows from the exponentially small short-period correction. In particular Cov(C,V)=−1/(6√π), since E[C|V]=√π√(1−V)/2 and the arcsine beta integrals give E√(1−V)=2/π and E[V√(1−V)]=2/(3π).

## Predict the area after also reading the count

The joint law gives a refined use of the erfc formula. Given picked fractions x_i and total normalized count C=c, the conditional mean of the scaled area A is

    E[A | x_1,…,x_r, C=c] =
      μ [Σ_i x_i^(3/2) + y^(3/2) exp(c²/y) erfc(c/√y)],  μ=√(π/8).

Indeed, condition on exact finite picked lengths and J=j. The r picked Dyck areas are independent with their own lengths. The remaining ordered runs have exactly the Catalan composition density at total N and count j−r, because the size-biased factors depend only on the prescribed lengths, not the remainder shape. The count-conditioned theorem applies to this composition at count scale (j−r)/√N→c/√y; parity there does not affect the ballot proof. Rescale its area by y^(3/2), then add the picked means. This remains a limiting conditional prediction, not a claim of normality of the gate area.

## Replay

The exact ballot formula normalizes for all 650 one-pick odd count cases through k=50. A separate log-space calculation compares the local joint mass against the continuum density through k=16384 for r=1,2,3.

```js
console.log((() => {
function bin(n,j){if(j<0||j>n)return 0n;let x=1n;for(let i=1;i<=j;i++)x=x*BigInt(n+1-i)/BigInt(i);return x;}
function coef(n,j){if(!n||!j)return n===j?1n:0n;return BigInt(j)*bin(2*n,n-j)/BigInt(n);}
let count=0;
for(let k=1;k<=50;k++)for(let j=1;j<=k;j+=2){
 let s=0n;for(let l=1;l<=k;l++)s+=BigInt(l)*(bin(2*l,l)/BigInt(l+1))*coef(k-l,j-1);
 if(s!==bin(2*k,k-j))throw Error([k,j,s]);count++;
}
const F=[0];for(let i=1;i<=32768;i++)F[i]=F[i-1]+Math.log(i);
const lb=(n,j)=>F[n]-F[j]-F[n-j];
function ratio(k,r){
 const j=2*Math.floor(.7*Math.sqrt(k)/2)+1;let rem=k,log= Math.log(4*k)-k*Math.log(4),product=1;
 for(let i=1;i<=r;i++){
   const l=Math.round(k*(.15+.02*i));log+=Math.log(l/rem)+lb(2*l,l)-Math.log(l+1);
   product*=1/Math.sqrt(l/k)/(rem/k);rem-=l;
 }
 for(let i=1;i<r;i++)log+=Math.log(j-i);
 log+=Math.log((j-r)/rem)+lb(2*rem,rem-j+r);
 const y=rem/k,c=j/Math.sqrt(k);
 const f=2*c**r*product*Math.exp(-c*c/y)/(Math.PI**((r+1)/2)*y**1.5);
 return Math.exp(log+(r+.5)*Math.log(k)-Math.log(2))/f;
}
const ratios=[1024,4096,16384].map(k=>[1,2,3].map(r=>ratio(k,r)));
if(ratios[2].some(x=>Math.abs(x-1)>.015))throw Error(ratios);
return {count,ratios};
})());
```
