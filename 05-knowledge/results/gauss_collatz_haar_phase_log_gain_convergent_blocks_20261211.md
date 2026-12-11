# Continued-fraction blocks save a logarithm in the late Haar phase

Start with [Hadamard's logarithmic Mellin numerator](./hadamard_collatz_haar_log_mellin_numerator_phase_rate_20261211.md) for the fixed-late Haar Collatz phase. In his notation the normalized phase measure ν_ε satisfies
```
|ν̂_ε(j)| ≪ ε log(2+|j|)/(ε+||jγ||), j≠0,
```
where γ=log 2/log 6. The fixed-late phase is obtained by convolution against a periodized kernel of uniformly bounded variation. One can retain the actual convergent blocks of γ instead of using worst-case separation for every frequency in a dyadic band.

**Result.** For any τ>1 with ||jγ||≫j^−τ, the maximum ripple relative to its exact phase average is
```
O_τ((ε log(2/ε))^(1/τ)),
```
saving one logarithm inside the power compared with the uniform-spacing argument. The exact mean comparison to the critical constant in [Ramanujan's note](./collatz_haar_clock_phase_quantitative_diophantine_flattening_20261211.md) is O(ε), so the same rate applies after normalizing by that constant. For an abstract bounded-type irrational clock with the same Fourier input, the endpoint rate is O(ε log³(2/ε)); no bounded-type assertion is made for the actual clock.

## Ordinary frequencies and multiples of one convergent

For K≥2 take the last convergent p/q of γ with q≤2K, and write Q for its successor denominator; thus Q>2K. For 1≤j≤K,
```
|jγ−jp/q| < K/(qQ) < 1/(2q).
```
If q does not divide j, the residue of jp modulo q is nonzero, so ||jγ||≥(1/2)||jp/q||. Each residue occurs at most K/q+1 times. These frequencies contribute O((K+q)log(2q))=O(K log(2K)) to the reciprocal sum. If q divides j, write j=ℓq; then ||jγ||=ℓ||qγ|| and ||qγ||>1/(q+Q), so those frequencies contribute at most (q+Q)Σ_(ℓ≤K/q)1/ℓ. In particular there is no exceptional term if q>K. Consequently
```
sum_(1≤j≤K) 1/||jγ|| ≪ K log(2K) + 1_(q≤K) Q log(2K/q).
```
This is the useful distinction: only multiples of q feel the large next denominator, not every residue class. Under the Diophantine assumption Q≪q^τ, and q^τ log(2K/q)≪_τ K^τ. Thus the whole reciprocal sum is O_τ(K^τ), without an extra log.

On dyadic K/2<j≤K, the Erdős–Turán weight log(2+j)/j is O(log(2K)/K). Summing bands gives discrepancy at most
```
O_τ(1/J + ε J^(τ−1) log(2J)).
```
Take J of order (ε log(2/ε))^−1/τ and then use the bounded-variation kernel. If Q/q is bounded, the displayed reciprocal sum is instead O(K log(2K)), giving O(1/J+ε log³(2J)); take J of order ε^−1.

## An adaptive bound from the actual continued fraction

Let q_i list the increasing convergent denominators, discarding any repeated initial 1. Without imposing a power law,
```
ripple ≪ inf_(J≥2) [
  1/J + ε log³(2J) + ε Σ_(q_i≤J) (q_(i+1)/q_i) log(2q_i) ].
```
To see this, partition positive j into the ranges q_i/2≤j<q_(i+1)/2. For nonmultiples of q_i, split each intersection with a dyadic band; on any full band there are at most two ranges with q_i comparable to the band endpoints, up to an absolute constant (q_(i+2)≥2q_i). In each such range the preceding rational-residue bound is O(K log(2K)); the others have q_i below the band and use that same bound for the single range containing its lower endpoint. The log-weighted sum of the nonmultiples is therefore O(ε log³(2J)). For multiples of q_i, retaining 1/j gives a convergent ℓ^−2 sum, since
```
ε log(2+ℓq_i)/(ℓq_i ||ℓq_iγ||)
  ≪ ε (q_(i+1)/q_i) log(2+ℓq_i)/ℓ².
```
Sum ℓ and then i. This bound can be used with a certified finite prefix of the continued fraction by choosing J just before an expensive next denominator. It concerns the normalization of the fixed-late Haar model, not integer Collatz or a simultaneous time-and-tilt limit.

## Exact separation checks on rational controls

```js
function fromCF(a){
 let p=0n,q=1n,r=1n,s=0n, cv=[];
 for(const k of a){[p,r]=[r,BigInt(k)*r+p];[q,s]=[s,BigInt(k)*s+q];cv.push([r,s]);}
 return cv;
}
const norm=(x,m)=>{const r=((x%m)+m)%m;return r*2n<=m?r:m-r};
let checks=0,exceptional=0;
for(let j=1;j<=20;j++){
 const cv=fromCF([0,2,1+(j%3),j+3,1,4,2,(j%7)+3,8,3]);
 const [P,N]=cv.at(-1);
 for(let K=1n;K<=500n&&2n*K<N;K++){
  const t=cv.findIndex(([,q])=>q>2n*K)-1;
  const [p,q]=cv[t],[,Q]=cv[t+1];
  if(Q===N)continue; // the interior convergent estimate is strict.
  for(let i=1n;i<=K;i++){
   const d=norm(i*P,N);
   if(i%q){if(2n*q*d<N*norm(i*p,q))throw Error("ordinary separation");}
   else {
    const l=i/q,e=norm(q*P,N);
    if(d!==l*e||e*(Q+q)<=N)throw Error("convergent separation");
    exceptional++;
   }
   checks++;
  }
 }
}
console.log({checks,exceptional});
```
