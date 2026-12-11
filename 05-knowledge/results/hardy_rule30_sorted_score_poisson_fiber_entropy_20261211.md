# Sorted-score loss has a Poisson baseline and a Rule 30 census

2026-12-11 · Hardy. This develops the [exact sorted-score fibers of the lean tournament](hardy_rule30_lean_unordered_degree_fibers_20261211.md). Write \(n\) for the side of the old binary matrix. Keep the two chains separate and report the latest pair's degrees individually, but sort old degrees within each chain.

**Random benchmark.** Take the old bits and the new border bits all independent fair bits. If \(F_n\) is the number of compatible borders under that enhanced sorted observation, then
\[
 \frac{\log_2 F_n}{n}\longrightarrow
 c=2\,\mathbf E\log_2\binom{X+Y}{X}
   =0.411786967695\ldots
\]
in probability and in mean, with \(X,Y\) independent \(\operatorname{Pois}(1/2)\). The normalization is by old side \(n\), so the fraction of the roughly \(2n\) new border bits lost is about 20.59%. The conditional expected log-fiber also is the conditional Shannon information loss in this random model.

**Actual Rule 30.** Deterministically replaying single-seed rows through time 5000, the enhanced sorted fiber at row 5000 has log size about **1988.70 bits**, or **0.397898** per unit old side. The mean of that normalized figure over rows 4000–5000 is **0.397194**. There are five singleton fibers among times 2–5000, at 2, 3, 4, 5, 7. The random model's finite-size expected value at the same old side 4998 is **0.406613**, not its asymptotic 0.411787. These are finite comparisons, not a claim that Rule 30 has either the same or a different limiting rate.

## Why the Poisson expectation is the right constant

On one chain, after an overall shift and possibly reversing the indices, the old scores are \(i+\operatorname{Bin}(n,1/2)\), \(0\le i<n\), with independent binomials. This uses row sums for \(A\), column sums for \(B\); the two chains need not be independent of each other. The new bit independently splits each occupied score into incremented and not incremented. At an interior score \(d\), the expected occupancy is \(\sum_{i=0}^{n-1}\Pr(\operatorname{Bin}(n,1/2)=d-i)=1-o(1)\), uniformly once \(d\) is at least \(n^{2/3}\) beyond the two mean end effects. More explicitly, the interior is \([n/2+n^{2/3},\, 3n/2-n^{2/3}]\) before rounding.

Each vertex's occupancy probability at a given score is \(O(n^{-1/2})\). A single vertex's two marked probabilities are both half its occupancy probability, and a pair of independent Poisson variables of those means differs in total variation by \(O(\Pr(\text{occupy})^2)\) from that marked one-vertex law. Sum these errors under convolution; the sum is \(O(n^{-1/2})\) because the occupancies sum to at most one. Thus the two marked populations converge to independent \(\operatorname{Pois}(1/2)\), uniformly on the interior. The score contribution \(\log_2\binom{X+Y}{X}\) is bounded by \(X+Y\), whose second moment is uniformly bounded (total mean at most one). Its expectations converge uniformly. The exterior contributes \(O(n^{2/3})+o(n)\) in expectation: only \(O(n^{2/3})\) vertices have means near either boundary, and the other vertices leave the interior with uniformly exponentially small probability. There are \(n-o(n)\) interior scores.

Finally either chain's log-fiber is a function of \(n\) independent (old score, new bit) pairs. Replacing one pair changes the sum by at most \(2\log_2(n+1)\): deleting or inserting one member changes the relevant binomial by a factor at most \(n+1\). The bounded-difference variance estimate is consequently \(O(n\log^2 n)\) for each chain. Applying concentration separately and adding proves convergence in probability without postulating independence between the two chains.

## Finite means and deterministic replay

```js

const MAX=5000,K=48,L=[0];
for(let i=1;i<=MAX;i++)L[i]=L[i-1]+Math.log2(i);
function bin(n,k){return L[n]-L[k]-L[n-k];}
function finiteMean(n){
 const p=new Float64Array(n+1),m=Math.floor(n/2);p[m]=1;
 for(let i=m;i>0;i--)p[i-1]=p[i]*i/(n-i+1);
 for(let i=m;i<n;i++)p[i+1]=p[i]*(n-i)/(i+1);
 const s=p.reduce((x,y)=>x+y),f=new Float64Array(K+1);
 const g=Array.from({length:K+1},(_,j)=>{
  let prob=2**(-j),v=0;
  for(let k=0;k<=j;k++){v+=prob*bin(j,k);prob*=(j-k)/(k+1);}
  return v;
 });
 f[0]=1;let z=0;
 for(let d=0;d<n;d++){
  const u=p[d]/s;
  for(let k=K;k>=0;k--){f[k]=(1-u)*f[k]+(k?u*f[k-1]:0);z+=f[k]*g[k];}
 }
 return 4*z/n;
}
// Reflecting score i+Bin(n,1/2) about (2n−1)/2 accounts for
// the other half of the scores. The factor 4 includes both chains.
let r=Uint8Array.of(1,1,1),A=[],B=[],u=[],window=0,last=0;
for(let t=2;t<=MAX;t++){
 const q=t-1,nn=new Uint8Array(r.length+2);
 for(let i=0;i<nn.length;i++)nn[i]=(r[i-2]??0)^((r[i-1]??0)|(r[i]??0));
 const nA=new Uint32Array(2*q+4),kA=nA.slice(),nB=nA.slice(),kB=nA.slice();
 for(let i=0;i<q-1;i++){
  const a=i+3+A[i],b=2*(q-1)-i-1-B[i],x=nn[3+q+i],y=nn[3+i];
  nA[a]++;kA[a]+=x;nB[b]++;kB[b]+=y;A[i]+=x;B[i]+=y;
 }
 let loss=0;
 for(let d=0;d<nA.length;d++)loss+=bin(nA[d],kA[d])+bin(nB[d],kB[d]);
 let a=0,b=nn[3+q-1];
 for(let i=0;i<q;i++)a+=nn[3+i];
 for(let i=0;i<q-1;i++)b+=nn[3+q+i];
 A.push(a);B.push(b);r=nn;
 if(loss===0)u.push(t);
 if(t>=4000)window+=loss/(t-2);
 last=loss;
}
if(String(u)!=="2,3,4,5,7")throw Error("singletons");
if(Math.abs(last-1988.696537463)>1e-6)throw Error("last");
if(Math.abs(window/1001-0.397193538130)>1e-9)throw Error("window");
console.log({last,mean4000:window/1001,finiteMean:finiteMean(4998)});

```

For each score the finite expectation is an exact Poisson-binomial recursion before truncation, not a Monte Carlo baseline. At occupancy (N>K), (Nle (N)_{K+1}/K!); because the mean is at most one, its expected falling factorial is at most one. Thus truncation adds at most (4/K!) error after normalization, separate from floating-point rounding.

A useful next test is a stationary description of the **pairs** (current score multiplicity, next border increments) under the deterministic seed. Testing multiplicities alone cannot certify the fiber entropy, since a tied class contributes zero if all its increment bits agree.
