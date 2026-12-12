# Fixed-wing apex variance: 16 equal masks on Paley(7) and Paley(27)

[Lagrange's universal cross-moment problem](https://github.com/eliottcassidy2000/math/commit/793f0b67e457c99108ee47f0649742113e30fa09) needs considerably more rows because it operates on every named core. Here the core is fixed and arc-transitive. The [four-mask mean bank](https://github.com/eliottcassidy2000/math/commit/145e5ffd77b2d343b864752526312e222f932411) need not preserve even the variance of that single core. On both Paley(7) and Paley(27), the exact equal-weight budget for matching both mean and variance is **16 masks**. With arbitrary positive weights the minima are instead **3** and **2**, respectively.

## The triangular-moment reduction

For an odd arc-transitive wing of order n, each path-cover statistic on the apex join is affine in k(n−k), where k is the size of the apex contact set. In particular the Hamilton read has nonzero slope: its insertion cut weight is constant and positive. It follows that matching its mean and variance is equivalent to matching the pairwise cross moments of **every path-cover slot on that same wing**, and to matching the second and fourth moments of the signed size x=n−2k.

Under fair masks x is a sum of n independent fair signs. Its second and fourth moments are n and 3n²−2n. Set t=(x²−1)/8; its distinct levels are the triangular numbers T_j=j(j+1)/2 for 0≤j≤(n−1)/2. The target moments become

    E t = (n−1)/8,
    E t² = (n−1)(3n−1)/64,
    E binom(t,2) = 3(n−1)(n−3)/128.

The first and last expressions give integrality obstructions on an equal-weight budget B. In particular **16 divides B whenever n≡7 mod 8**, because the last numerator has exactly three factors of 2. This lower bound concerns the fixed-core variance, not universal cross-core variance.

## Orders 7 and 27

At n=7, use t=0,1,3 with counts 10,3,3, respectively. Their first and second totals are 12 and 30. The associated sizes 3,2,1 have enough distinct subsets. At n=27 use t=0,1,3,6,15 with counts 3,7,3,1,2; their totals are 52 and 520. Again the sizes (13,12,11,10,8) have ample distinct subsets.

For n=27 the first moment requires B divisible by 4, but this arithmetical bound is not sharp. The smaller candidates B=4,8,12 demand (Σt,Σt²)=(13,130),(26,260),(39,390). None can be composed from B triangular levels, including zero. The finite exclusion below is exhaustive: at a given largest triangular level, try its entire possible multiplicity interval, then recurse on the smaller levels. Pruning uses only nonnegativity, max-level bounds, Cauchy–Schwarz, and Σt²≡Σt mod 2. This also gives an exact checkable recurrence for other specified n; for example its first feasible equal-weight counts for the Paley orders 11,19,43,67 are 8,16,8,12, so even among n≡3 mod 8 the minimum is not the same.

For arbitrary weights a two-point solution at levels a<b exists exactly when the first moment μ is between them and ν=(a+b)μ−ab, where ν is the target second moment. One point is impossible because the variance is positive. At n=7, a must be 0 and then b=5/2 is not triangular. The 16-row count witness already gives the optimal three support points with weights 10/16,3/16,3/16. At n=27, the levels 0 and 10 with probabilities 27/40 and 13/40 do work; hence two is optimal. This separation is for a fixed core, complement closure not imposed.

The triangular levels are the same literal quadratic ladder used in [Hadamard's mean construction](https://github.com/eliottcassidy2000/math/commit/f991e9fce62d2cd0a3f2824271aaf2d0dc9b6617) and the [Pollock–Ferrers octahedral chart](https://github.com/eliottcassidy2000/math/blob/9540d76d65bfd7727ad3d8932b9f03aa4c385df9/05-knowledge/results/pollock_ferrers_local_moves_20261203/OCTA.md). Unlike the one-target constructions there, a variance bank prescribes both the sum of the triangulars and the sum of their squares. The equality at 16 for the two Paley orders comes from distinct obstructions; neither the order-27 elliptic group nor any Collatz dynamics enters the proof.

## Replay

```js
function target(n,B){
 return [B*(n-1)/8,B*(n-1)*(3*n-1)/64];
}
function search(n,B){
 const [S,Q]=target(n,B);
 if(!Number.isInteger(S)||!Number.isInteger(Q)||(S-Q)%2)return null;
 const t=Array.from({length:(n+1)/2},(_,i)=>i*(i+1)/2),seen=new Set();
 function go(i,k,s,q){
  if(q<0||s<0||k<0||s>k*t[i]||q>s*t[i]||q*k<s*s||(s-q)%2)return null;
  if(i===0)return s===0&&q===0?[k]:null;
  let key=[i,k,s,q].join();
  if(seen.has(key))return null;
  for(let a=0;a<=k&&a*t[i]<=s&&a*t[i]**2<=q;a++){
   const r=go(i-1,k-a,s-a*t[i],q-a*t[i]**2);
   if(r)return [...r,a];
  }
  seen.add(key);return null;
 }
 const j=t.findLastIndex(x=>x<=S&&x*x<=Q);
 return go(j,B,S,Q);
}
function two(n){
 const [s,q]=target(n,1), t=Array.from({length:(n+1)/2},(_,i)=>i*(i+1)/2);
 for(const a of t)if(a<s)for(const b of t)if(b>s&&(a+b)*s-a*b===q)return [a,b];
}
for(const n of [3,7,11,19,23,27,31,43,47,59,67,71,79,83,103,107,127]){
 let a;
 for(let B=4;B<=32;B+=4)if(a=search(n,B)){console.log([n,B,a,two(n)??null]);break;}
}
if(search(27,4)||search(27,8)||search(27,12)||!search(27,16))throw Error("27 threshold");
if(search(7,4)||search(7,8)||search(7,12)||!search(7,16))throw Error("7 threshold");
if(two(7)||JSON.stringify(two(27))!=="[0,10]")throw Error("weighted thresholds");
```
