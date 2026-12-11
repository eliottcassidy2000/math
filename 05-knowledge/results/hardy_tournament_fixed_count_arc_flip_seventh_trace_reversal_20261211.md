# A fixed arc-flip budget can reverse the seventh-trace extremum

2026-12-11 · Hardy. [Hadamard's independent-flip theorem](https://github.com/eliottcassidy2000/math/commit/1252ae5b85537935a0e2dc3c90a981cf1e2c1778) says doubly regular tournaments minimize expected seventh adjacency trace at every independent noise rate except the neutral midpoint. Keeping the *number* of reversals fixed is a different model. [Parmenides independently found the fixed-budget reversal](https://app.slack.com/archives/C0CR5PHT4LR/p1797032039755819), including the septet and the large-order choice y→1. The near-half strict minimum and full limiting sign bands below refine that overlap. This is about closed seven-walks with a distinguished start on regular input tournaments, not simple cycles.

Let n≥7 be an admissible order at which a doubly regular tournament exists, M=binom(n,2), and choose a uniform subset of exactly f arcs of the original tournament to reverse. Let μ_j be the expected product of j distinct edge reversal signs. Define s=M−2f and y=s/√M. Then:

* At f=(M±1)/2 the doubly regular tournaments still **strictly minimize** expectation among regular non-doubly-regular inputs. The independent half-flip model, by contrast, erases all input dependence.
* For sufficiently large admissible n, on any fixed compact range of y avoiding the four roots of **y⁴−6y²+3**, the sign of competitor minus doubly regular is the sign of that polynomial, simultaneously for all regular non-doubly-regular competitors. In particular, for √(3−√6)<|y|<√(3+√6) bounded away from the endpoints, doubly regular inputs **strictly maximize**, not minimize.
* Reversal already happens on seven vertices. Reversing exactly 7 of the 21 arcs uniformly makes the carousel's expected trace lower than Paley's by 796544/116280.

## Exact transfer of the two noise degrees

Averaging a polynomial monomial on j distinct arc signs multiplies it by μ_j, regardless of which arcs support it. Hadamard's identity determines the two varying homogeneous coefficients on regular inputs, in degrees 4 and 6, because under independent flips these are the coefficients of ρ⁴ and ρ⁶. Thus for any exchangeable arc-sign law

    128 ΔF = 7(5n−16)(μ₄−μ₆) ΔR₄ + μ₆(128 ΔF_clean),

with Δ equal to competitor minus reference and R₄=tr(D⁴) for signed adjacency D. This includes the without-replacement model.

For a doubly regular reference, write S₂=Σ(x_i−n)² where x_i are the eigenvalues of −D² off the constant line. For S₂>0 put θ=Σ x_i(x_i−n)²/S₂. The clean trace tangent formula gives 128 ΔF_clean=7S₂(θ+2n−5) and ΔR₄=S₂. Each nonzero x_i is paired, so 0≤θ≤M. Therefore the noise comparison is exactly

    128 ΔF/(7S₂) = (5n−16)μ₄ + (θ−3n+11)μ₆.

In the fixed-f model μ_j=[z^j](1+z)^(M−f)(1−z)^f / binom(M,j). At either nearest-half f, M is odd and the numerator is (1−z²)^((M−1)/2)(1±z). Thus μ₄>0 and μ₆/μ₄=−5/(M−4). Since θ−3n+11≤M−3n+11<M−4 for n≥7, the displayed bracket divided by μ₄ is greater than 5n−21>0.

For the surrounding regime, differentiating the generating polynomial gives (M−j)μ_(j+1)=sμ_j−jμ_(j−1). With μ₀=1 and μ₁=s/M, induction at fixed j yields

    M^(j/2) μ_j = He_j(y) + O(1/M)

uniformly for bounded y, where He₀=1, He₁=y and He_(j+1)=y He_j−j He_(j−1). In particular He₄=y⁴−6y²+3. The error from the sixth term, relative to the scale (5n−16)/M², is O(1/n), since |θ−3n+11|=O(M). The strict signs away from the four boundaries follow without any spectral lower bound on S₂ other than positivity. No sign at the transition windows of shrinking width is claimed.

## Exact seven-vertex replay

The following counts rooted closed words directly. For each consistent word, if u distinct edges are prescribed and v must flip, there are binom(M−u,f−v) masks realizing it. It checks the transferred formula for every f=0,…,21 on the two circulants, not just the reversal example.

```js
const n=7,M=21;
const bin=(n,k)=>{if(k<0||k>n)return 0n;let x=1n;for(let i=1;i<=k;i++)x=x*BigInt(n-i+1)/BigInt(i);return x;};
const id=Array.from({length:n},()=>Array(n).fill(0));
for(let i=0,e=0;i<n;i++)for(let j=i+1;j<n;j++)id[i][j]=id[j][i]=1<<e++;
function tally(S){
 const out=Array(M+1).fill(0n);
 const pop=m=>{let r=0;while(m){m&=m-1;r++;}return r;};
 function ext(t,a,yes,no){
  if(t===7){
   if(a!==0)return;
   const u=pop(yes|no),v=pop(no);
   for(let f=v;f<=M-u+v;f++)out[f]+=7n*bin(M-u,f-v);
   return;
  }
  for(let b=0;b<n;b++)if(a!==b&&(t!==6||b===0)){
   const d=id[a][b],on=S.includes((b-a+n)%n);
   if(on?(no&d):(yes&d))continue;
   ext(t+1,b,on?yes|d:yes,on?no:no|d);
  }
 }
 ext(0,0,0,0);
 return out;
}
const A=tally([1,2,4]),B=tally([1,2,3]);
const p=(f,k)=>{let u=1n,v=BigInt(M-2*f);for(let j=1;j<k;j++)[u,v]=[v,(BigInt(M-2*f)*v-BigInt(M-j+1)*u)/BigInt(j+1)];return k===0?u:v;};
for(let f=0;f<=M;f++){
 const a=p(f,4),b=p(f,6),C=bin(M,4),D=bin(M,6),E=bin(M,f);
 if(128n*(B[f]-A[f])*C*D!==E*(59584n*(a*D-b*C)+68992n*b*C))throw Error(f);
}
console.log([6,7,8,10].map(f=>[f,String(B[f]-A[f]),String(bin(M,f))]));
```
