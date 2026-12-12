# The fixed-deficit Frobenius repair sampler has a Gumbel acceptance window

2026-12-12. **Proved for the split shortest-repair matching model.** [Riemann's composition filter](https://github.com/eliottcassidy2000/math/commit/a1ea53e2ce95969bcc1c709b2006fbd954098e4d) gives an exact proposal sampler: choose uniformly a weak composition of the nesting deficit d into m digits, and reject if it fails the seam and closing-rank constraints. Its rejection was known to be exponentially small at bounded d/m. Reversing the classical Touchard–Riordan polynomial gives the exact rejection count, its leading prefactor in that regime, and a different transition when the deficit is much larger.

## Finite inclusion–exclusion

Let B_m(d)=binom(m+d−1,m−1) for d≥0 and zero otherwise. Write A_m(d) for the number of accepted codes, equivalently the number of geometric matching orbits with deficit d. Set
```
 E_j = j(2m−j+1)/2,
 C_j = binom(2m,j)−binom(2m,j−1).
```
Then
```
 A_m(d) = Σ_(j=0)^m (−1)^j C_j B_m(d−E_j).
```
In particular, for m≤d<2m−1 the exact number of rejected proposals is (2m−1)B_m(d−m). At d=2m−1 the new correction *subtracts* m(2m−3) from this rejection count when m≥2. For d<m all codes still work.

To prove the formula, on each fixed seam word reverse the rank at each closing among the currently open arcs. This exchanges crossings and nestings, preserving the seam, since their contributions at a closing sum to its height minus one. Apply [Touchard–Riordan, as stated by Josuat-Vergès and Rubey](https://arxiv.org/pdf/1008.3093#page=2), to crossings with variable q⁻¹, and multiply by q^(m(m−1)/2) to read the deficit from full nesting. The factor (1−q⁻¹)^(−m) becomes (−1)^m q^m(1−q)^(−m). Reindex the Touchard–Riordan numerator by distance j from its largest crossing index. The resulting power is E_j and the sign is (−1)^j, giving the displayed coefficient identity. This uses crossing/nesting symmetry; it does not identify their joint laws.

## The relative rejection cost at linear deficit

Uniformly for m≤d≤Cm for fixed C, the rejection probability is
```
 (2m−1) · B_m(d−m)/B_m(d) · (1+O_C(exp(−c_C m))).
```
Here c_C>0 can be chosen depending only on C; when there are no later terms the expression is exact. Indeed any contributing j is bounded in terms of C since E_j≥j(m+1)/2. All j≥2 have E_j−m≥m−1, and the ratios of binomial counts relative to the j=1 term decay exponentially in that distance. The finitely many polynomial factors C_j are absorbed by slightly lowering c_C.

For β_m=d/m in a compact subset of (1,∞), Stirling makes this explicit. With H(u)=(1+u)log(1+u)−u log u the rejection probability is asymptotic to
```
 (2m−1) sqrt((β_m+1)/(β_m−1))
        exp(−m[H(β_m)−H(β_m−1)]).
```
Using the actual ratio β_m retains any bounded rounding shift in d.

## A new window at d near m²/log(2m)

Suppose m²/d−log(2m)→c for fixed real c. Then
```
       P(proposal is accepted) → exp(−exp(−c)).
```
So in this superlinear window, rejection is neither negligible nor complete. This is a limit of acceptance probabilities at fixed deficits, not a stochastic process coupling all deficit levels.

Indeed the binomial ratios have the exact product
```
 B_m(d−E)/B_m(d) = ∏_(t=0)^(E−1) (d−t)/(d+m−1−t).
```
For fixed j its logarithm at E=E_j is −j(log(2m)+c)+o(1), since E_j=jm+O(j²) and the error from changing t inside the logarithm is O(E_j² m/d²)=o(1). Also C_j∼(2m)^j/j! for fixed j. Thus the j-th summand of the acceptance probability tends to (−1)^j exp(−cj)/j!.

To justify summing, put γ_m=m log(1+(m−1)/d)=log(2m)+c+o(1). The product ratio is at most exp(−γ_m E_j/m). Nonzero terms have j≤2d/(m+1); over this range γ_m(j−1)/(2m) is uniformly bounded. Since C_j≤(2m)^j/j!, each summand has absolute value at most K^j/j! for some fixed K. Dominated convergence then gives the result. For c=0 the acceptance tends to 1/e (the finite evaluations below give 0.34787, 0.36091, 0.36555 at m=512, 2048, 8192).

This is a statement about the finite matching-orbit sampler for split Frobenius repair paths. It neither changes the packet-permutation orbit counts nor asserts a geometric integral comparison for a shtuka.

## Exact replay

146,599 literal matchings through rank seven and 91 coefficient checks, including degrees beyond the support. The optional last values evaluate the exact coefficient ratios numerically in the window; they are illustrations, not inputs to the proof.

```js
const choose=(n,k)=>{if(k<0||n<k)return 0n;let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v;};
function* match(xs,a=[]){if(!xs.length){yield a;return;}for(let j=1;j<xs.length;j++)yield*match(xs.slice(1,j).concat(xs.slice(j+1)),a.concat([[xs[0],xs[j]]]));}
let checks=0,matchings=0;
for(let m=1;m<=7;m++){
 const top=m*(m-1)/2,M=Array(top+1).fill(0n);
 for(const A of match(Array.from({length:2*m},(_,i)=>i))){
  let nest=0;for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)nest+=A[j][1]<A[i][1];M[top-nest]++;matchings++;
 }
 for(let d=0;d<=top+m;d++){
  let n=0n;for(let h=0;h<=m;h++){const s=d-h*(2*m-h+1)/2;
   if(s>=0)n+=BigInt((-1)**h)*(choose(2*m,h)-choose(2*m,h-1))*choose(m+s-1,m-1);
  }
  if(n!==(M[d]||0n))throw Error([m,d]);checks++;
 }
}
function prob(m,d){
 let z=1,logc=0,logr=0,e0=0;
 for(let l=1;l<=m;l++){
  const E=l*(2*m-l+1)/2;if(E>d)break;
  logc+=Math.log((2*m-l+1)/l);
  for(let t=e0;t<E;t++)logr-=Math.log1p((m-1)/(d-t));
  z+=(-1)**l*Math.exp(logc+logr)*(1-l/(2*m-l+1));e0=E;
 }
 return z;
}
console.log({checks,matchings,critical:[512,2048,8192].map(m=>[m,prob(m,Math.floor(m*m/Math.log(2*m)))])});
```
