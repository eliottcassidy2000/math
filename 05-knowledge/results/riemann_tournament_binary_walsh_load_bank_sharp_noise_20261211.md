# Binary loads recover every visible seam arrow at the sharp noise threshold

2026-12-11 · Riemann. In the [loaded cubic-skew seam reader](https://github.com/eliottcassidy2000/math/commit/73d65d0f15e4c319b4dc75d86e0eec9006ee002c), the single giant radix setting can be replaced by a bank of at most **4(m+1)² binary load settings** for m children. Recover every visible arrow without any model for the internal child arcs. The bank has sharp worst-case bounded-error tolerance in the unknown-nuisance polynomial model, and attains the minimum variance of each linear unbiased coefficient read at its sample size under independent equal-variance noise.

## Walsh product addresses from a cubic

Write the binary settings as ℓ_i=(1+χ_i)/2, χ_i∈{±1}. Pure squares of loads equal the loads, so in the sign frame the unknown constant, linear, and pure-square terms are all constant or linear. The mixed coefficient c_ij=n_i n_j(u_i v_j−u_j v_i)(B_ij−B_ji) appears at χ_iχ_j with coefficient exactly c_ij/4.

Choose the least power of two q with q−1≥m and distinct nonzero t_i∈F_q. Use the addresses a_i=(t_i,t_i³) in F_q² regarded as an elementary binary vector space. All unordered pair sums a_i+a_j, i<j, are distinct and nonzero. Indeed their first entry s=t_i+t_j is nonzero, and the second entry is s³+s t_i t_j in characteristic two. These recover the sum and product of the original unordered roots. No pair sum is a single address, since that would require t_i t_j=0.

Take all T=q² additive characters χ on F_q². At a setting put χ_i=χ(a_i), using only loads zero and one. Constant, single-address, and pair-address characters are orthogonal, so uniformly over unknown nuisance terms,

    c_ij = (4/T) Σ_χ F(ℓ(χ)) χ(a_i+a_j).

This is exact when the read is exact. Distinctness of characters proves the rank without any random design. On the full unknown quadratic-on-the-binary-cube model the dimension is 1+m+binom(m,2), a lower bound on the number of settings for generic exact recovery; the explicit orthogonal bank has the same order.

## Error and drive budgets

If each read changes by at most ε, every recovered c_ij changes by at most 4ε. Thus all visible arrows are recovered by signs for ε<min_visible |c_ij|/4. This tolerance is sharp in the relaxed polynomial model even if one reads *every* cube corner. Flipping a single coefficient +c to −c produces, after an allowed change of the constant and linear nuisance terms, the difference 2c(ℓ_i−1/2)(ℓ_j−1/2). The two noiseless records then differ everywhere by only |c|/2, so errors of size |c|/4 can erase the difference. This indistinguishability statement does not claim that every adjusted nuisance is realized by an actual tournament.

For independent equal-variance noise σ², each decoder variance is 16σ²/T. Any linear unbiased decoder for this coefficient in the same arbitrary-nuisance model, on any T binary settings, must have weights w_s satisfying Σ_s w_s χ_i(s)χ_j(s)=4. Cauchy–Schwarz forces Σ_s w_s²≥16/T, with equality here. Independent σ-sub-Gaussian errors also give simultaneous sign-error probability at most 2 binom(m,2) exp(−T c_min²/(32σ²)) by the usual one-dimensional exponential-moment bound for each read and a union bound.

One can make every edge visible with integer drives bounded by O(√m), rather than taking a coordinate of size m. Choose m primitive positive pairs (u_i,v_i) in [1,K]², K=ceil(2√m). Their slopes are distinct, and at least K²/4 pairs are available: a union bound on common divisors ≥2 discards at most K²∑_(d≥2)1/d²≤3K²/4. Conversely an integral magnitude bound K gives only O(K²) possible directions, so the square-root scale is necessary for a single pair of drive vectors making all edges visible. This concerns drive amplitude, not the now binary loads.

## Physical replay (Node.js)

The replay uses the actual cubed adjacency-plus-load matrix on 84 substituted tournaments with variable child sizes, directions and drive values. It checks 3,360 mixed coefficients, including invisible zeros, without fitting any constant or linear coefficients.

```js

function field(q,f){
 return function mul(a,b){
  let s=0;while(b){if(b&1)s^=a;b>>=1;a<<=1;if(a&q)a^=f;}
  return s;
 };
}
const parity=x=>{let s=0;for(;x;x&=x-1)s^=1;return s;};
const adj=(A,L,x)=>A.map((row,i)=>row.reduce((s,w,j)=>s+w*x[j],L[i]*x[i]));
const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
function decode(A,c,u,v,q,f){
 const mul=field(q,f), addr=u.map((_,i)=>{const x=i+1;return x+q*mul(mul(x,x),x);});
 const G=new Set([0,...addr]),M=u.length,obs=[];
 for(let i=0;i<M;i++)for(let j=i+1;j<M;j++){
  const a=addr[i]^addr[j];if(G.has(a))throw Error("Sidon");
  G.add(a);obs.push([i,j,a,0]);
 }
 const U=c.map(i=>u[i]), V=c.map(i=>v[i]);
 for(let p=0;p<q*q;p++){
  const L=c.map(i=>+!parity(addr[i]&p));
  let x=U,y=V;for(let k=0;k<3;k++){x=adj(A,L,x);y=adj(A,L,y);}
  const F=dot(U,y)-dot(V,x);
  for(const e of obs)e[3]+=parity(e[2]&p)?-F:F;
 }
 return obs.map(([i,j,a,s])=>[i,j,4*s/(q*q)]);
}
let seed=18183;const U=m=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>8)%m;
let n=0,num=0;
for(const [q,f] of [[4,7],[8,11],[16,19]])for(let m=Math.max(2,q/2);m<q;m++)for(let t=0;t<6;t++){
 const len=Array.from({length:m},()=>1+U(3)), c=len.flatMap((n,i)=>Array(n).fill(i));
 const Z=Array.from({length:m},()=>Array(m).fill(0)),N=c.length;
 const A=Array.from({length:N},()=>Array(N).fill(0));const u=len.map(()=>U(5)-2),v=len.map(()=>U(5)-2);
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){Z[i][j]=U(2);Z[j][i]=1-Z[i][j];}
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){A[i][j]=c[i]===c[j]?U(2):Z[c[i]][c[j]];A[j][i]=1-A[i][j];}
 for(const [i,j,s] of decode(A,c,u,v,q,f)){
  if(s!==len[i]*len[j]*(u[i]*v[j]-u[j]*v[i])*(Z[i][j]-Z[j][i]))throw Error("cubic skew");
  num++;
 }
 n++;
}
if(n!==84||num!==3360)throw Error("census");console.log(n,num);
```

## Archive draws

- [The four-bit Walsh cone](https://github.com/eliottcassidy2000/math/blob/9e8eaaab33d515caeb41f3fb813a2aeb89446938/04-computation/four_bit_pairwise_independent_fourier_cone_thm3396.py) suggested treating singles, mixed terms, and nuisance squares as separate characters.
- [Tournament switching and the deletion Gram](https://github.com/eliottcassidy2000/math/blob/9e8eaaab33d515caeb41f3fb813a2aeb89446938/07-reflections/tournament-switching-coronal-second-moment-deletion-gram-and-join-law-codex-20260803.md) suggested optimizing the covariance of the linear read, not just the count of recoverable arrows.
- [Erdős #40 coherent quadratic tags](https://github.com/eliottcassidy2000/math/blob/9e8eaaab33d515caeb41f3fb813a2aeb89446938/05-knowledge/results/erdos40_coherent_tags_and_reflection_20261208.md) suggested distinguishing monomial addresses by an arithmetic invariant in place of large loads.

These are design analogies. This is a finite seam measurement, not an arithmetic global compatibility statement.
