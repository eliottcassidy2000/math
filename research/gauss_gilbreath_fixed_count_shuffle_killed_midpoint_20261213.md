# Fixed-count Gilbreath shuffles without a unit driver

[Shannon's two-amplitude shuffle law](https://github.com/eliottcassidy2000/math/commit/a15004163cef83fb02ac9793c10e0c4e4c996560) uses an all-unit run to erase the incoming height. The synchronization law below works without a single unit driver. Interpreting a marked pair through its midpoint gives a matrix of dimension M−1 and its spectral radius is the **exact** exponential rate of failure to synchronize the two parity classes under IID drivers.

Let n drivers form a fixed multiset of nonnegative integers with empirical law μ, maximum M≥2, and gcd one. Uniformly permute all n drivers, start at x∈{0,…,M}, and let b be the forced terminal parity. Define the killed midpoint matrix, indexed by 1,…,M−1, by
```
K(y,z) = sum of μ(c) over c such that |y−c|=z, with z>0.
```
For every 0≤l≤n the terminal law differs in total variation from π conditioned on parity b by at most
```
l(l−1)/(2n) + min(1, 1^T K^l 1).
```
Here E is the mean of μ, and the stationary probabilities are
```
π(0) = (1−μ(0))/(2E)
π(j) = (μ(j)+2 μ((j,∞)))/(2E),  j≥1.
```
In particular the even and odd conditional binary probabilities are respectively (1−μ(0))/E and [2(1−μ(0))−μ(1)]/E. For fixed empirical laws on a fixed support with positive masses bounded away from zero, taking l a sufficiently large multiple of log n gives O(log² n/n). This is a controlled shuffle of a supplied multiset, not a theorem about the chronological distribution of actual prime gaps.

## Why a two-point state is enough

A same-parity adjacent pair has form (y−1,y+1). Under a shared fold F_c, it coalesces exactly when c=y. Otherwise its two images still differ by two and their new midpoint is |y−c|. Thus the probability it has not coalesced after l IID ticks is exactly (K^l 1)(y). Both parity classes synchronize iff all their adjacent pairs coalesce. Therefore the probability of nonsynchronization is bounded below by max_y(K^l 1)(y) and above by 1^T K^l 1. Both bounds have the same exponential rate ρ(K) by finite-dimensional matrix norm equivalence and the spectral radius formula; equivalently take l-th roots. For fixed support of gcd one, Boudiba's lattice irreducibility (as reported in [Peigné–Woess, Lemma 3.2 and formula (3.3)](https://www.idpoisson.fr/peigne/wp-content/uploads/sites/27/2018/11/marchereflechie.pdf#page=3)) implies that every midpoint reaches zero. A shortest such path has length at most M−1 because intermediate surviving states lie in {1,…,M−1}. It follows that ρ(K)<1, and one can replace the sum bound by (M−1)(1−p_min^(M−1))^floor(l/(M−1)), where p_min is the least positive mass in μ.

For a direct reason the midpoint can hit zero, restrict drivers to a cap B at each stage. If d is the smallest positive available amplitude, repeated d brings the entire cap into [0,d]. For each old amplitude c=qd+r≥d, one application of c followed by q copies of d acts on [0,d] exactly as F_r; for c<d use c itself. Retain d and replace the other amplitudes by their remainders. These are *effective* folds on the new guard, with compositions in the original alphabet. The cap descends to the gcd, so once it is one, any integer entrance can be sent to zero by F_1 if needed. For a midpoint, stop at the first hit, so this argument only uses its usual transitions until killing.

## Why fixed counts preserve the parity-conditioned law

Normalize the known Boudiba invariant measure just cited; the total mass of the twice-rescaled weights is 2E. Since at least one odd amplitude has positive mass and every odd driver flips parity regardless of height, stationary parity is uniform. Given the entire driver word the final parity is thus still uniform, so conditioning on it does not change the IID word law. Couple the last l drivers in the fixed-count word to IID positions from the same multiset. The probability of a mismatch is at most the birthday bound l(l−1)/(2n). When tails match, their incoming heights have matching parity because their outgoing parity b matches. A synchronizing common tail forces equality regardless of the earlier chronology. This is the same boundary conditioning as in Shannon's proof, with the killed midpoint process instead of literal ones.

Example: half the drivers 2 and half 3. Then K=[[1/2,1/2],[1/2,0]], so ρ(K)=(1+sqrt(5))/4. The limiting conditional binary probabilities are 2/5 on the even rail and 4/5 on the odd rail, despite there being no unit drivers.

## Exact checks (2,350 support/length cases)

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const fold=(w,x)=>w.reduce((t,c)=>Math.abs(t-c),x);
let checks=0;
for(let M=2;M<=8;M++)for(let mask=1<<M;mask<1<<(M+1);mask++){
 const A=Array.from({length:M+1},(_,c)=>c).filter(c=>mask>>c&1);
 if(A.reduce(gcd)!==1)continue;
 const N=A.length, plus=A.filter(c=>c>0), mass=Array.from({length:M+1},(_,x)=>x===0?plus.length:Number(A.includes(x))+2*A.filter(c=>c>x).length);
 let nxt=mass.map(()=>0);for(let x=0;x<=M;x++)for(const c of A)nxt[Math.abs(x-c)]+=mass[x];
 if(nxt.some((v,i)=>v!==mass[i]*N))throw Error([A,mass,nxt]);
 let B=new Set([0]);for(let i=0;i<M-1;i++)for(let y=1;y<M;y++)if(A.some(c=>B.has(Math.abs(y-c))))B.add(y);
 if(B.size!==M)throw Error([A,B]);
 let v=Array(M).fill(1);v[0]=0;
 for(let t=0;t<=4;t++){
  let dead=Array(M).fill(0), bad=0;
  function visit(w){if(w.length<t){for(const c of A)visit([...w,c]);return}
   let r=false;for(let y=1;y<M;y++)if(fold(w,y-1)!==fold(w,y+1)){dead[y]++;r=true;}if(r)bad++;}
  visit([]);
  if(dead.some((u,y)=>u!==v[y])||bad<Math.max(...v)||bad>v.reduce((a,b)=>a+b))throw Error([A,t]);
  const w=v.map((_,y)=>y?A.reduce((r,c)=>r+v[Math.abs(y-c)],0):0);v=w;checks++;
 }
}
console.log({checks});
```
