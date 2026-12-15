# A three-clock cycle cannot realize its pairwise singular-series maxima

In the [two-clock phase envelope](https://github.com/eliottcassidy2000/each-problem/commit/6bba8d9e7e32266779a181808cc0022619ed9e6f), CRT lets one approach the product of local pair maxima. With three templates, it is still legitimate to optimize different primes independently, but not to optimize all three edges independently. For the mod-seven templates **1639, 12700, 9558**, the joint supremum of the product of the three normalized pair means is **strictly less than 98%** of the product of their individual suprema. This compares pairwise singular-series weights, not a three-prime frequency or the third mixed moment.

## Local gradient constraint, global CRT

Put one nonnegative phase \(h_i\) on each template \(i\). Let \(R_{ij}(h_j-h_i)\) be its normalized mixed mean with template \(j\). For a fixed finite graph \(G\) of desired pair comparisons, the exact joint supremum is
\[
\sup_{(h_i)}\prod_{ij\in E(G)}R_{ij}(h_j-h_i)
=\prod_p \max_{(a_i)\in\mathbb F_p^{V(G)}}\prod_{ij\in E(G)} R_{ij,p}(a_j-a_i).
\]
This is the CRT argument for two clocks applied simultaneously to the vertex phases. Fix one root phase per component at zero; every desired finite bank of local vertex phases then lifts to nonnegative integer phases by CRT. Uniform convergence of the remaining product follows from the same \(1+O(p^{-3})\) bounds for each pair and the finiteness of the comparison graph. The reverse inequality follows prime by prime. Local pair factors are positive for the stated tents and scale ray.

If \(G\) is a forest, every choice of edge phase differences integrates to vertex phases, so optimizing edges separately is exact. If \(G\) contains cycles, the separate-maxima product is attained locally iff one can select an optimizing phase from each edge's argmax set such that all directed cycle sums vanish. Thus the obstruction is already an exact additive compatibility condition, just as the [Project 11 one-cycle tag gluing test](https://github.com/eliottcassidy2000/math/blob/ace1762ed44eb66c5e4615b18c2603695c32b536/research/ramanujan_project11_weighted_one_cycle_mark_sharing.md) distinguishes local solutions from a joint marking. Here the constraints are in \(\mathbb F_p\), not binary color agreements. This also differs from [varying the translation ratios](https://github.com/eliottcassidy2000/math/blob/54f4331cadfb8cc5a2feee40e9982fe67e50703a/research/gilbreath-tent-translation-ratio-concurrency-alignment.md): all translations are fixed here and only the clock phases move.

## Explicit frustration at 19 and 23

Take the fully divisible scale ray \(s=Wt\), with common fixed translation \(W=255255\). At primes dividing \(W\), all local ratios are constant 1. Elsewhere write \(f_i(t)=p-\#\{j+B_jt\bmod p\}\), where \(B_j\) is the cumulative half-gap shape; the missing values count the local allowed entrances. Since the common factor \(2W\) is a unit, it does not affect the count. The pair correlator is \(\sum_t f_i(t)f_j(t+a)\), up to a positive multiplier independent of the shift. Use \(A=1639,B=12700,C=9558\). At \(p=19\) all three separate positive-orientation maxima require phase 12. A triangle cannot have \(h_B-h_A=12,\ h_C-h_B=12,\ h_C-h_A=12\) in \(\mathbb F_{19}\). The exact joint product of correlators is 687,504,990, versus the inconsistent product 689,832,885. At 23 the exact ratio of the joint to separate products is \(11810418912/11918756512\).

Multiplying the 47 prime factors from 19 through 251 gives a ratio about 0.978160529134, and the inequality with \(98/100\) is checked over the integers. Every later prime contributes at most one to this ratio, so the two-percent loss is rigorous without estimating the tail's sign or magnitude more accurately.

## Exact replay

```js
const A=[3,3,4,6,9,5,0,6,13,6,0,5,9,6,4,3,3];
const B=[4,4,3,1,4,8,13,7,0,7,13,8,4,1,3,4,4];
const C=[1,1,0,2,5,1,6,0,7,0,6,1,5,2,0,1,1];
function prof(z,p){const a=[0];for(let x of z)a.push(a.at(-1)+x);
return Array.from({length:p},(_,t)=>p-new Set(a.map((x,i)=>(i+x*t)%p)).size);}
function cross(u,v){const p=u.length;return Array.from({length:p},(_,h)=>u.reduce((s,x,i)=>s+x*v[(i+h)%p],0));}
function at(p){
 let [a,b,c]=[A,B,C].map(z=>prof(z,p)), X=cross(a,b),Y=cross(a,c),Z=cross(b,c);
 let MAX=[X,Y,Z].map(x=>Math.max(...x)),best=0,w=[];
 for(let i=0;i<p;i++)for(let j=0;j<p;j++){
   let val=X[i]*Y[j]*Z[(j-i+p)%p];
   if(val>=best){if(val>best)w=[];best=val;w.push([i,j]);}
 }
 return {p,best,individual:MAX.reduce((a,b)=>a*b),MAX,w,locs:[X,Y,Z].map((a,j)=>a.flatMap((x,i)=>x===MAX[j]?[i]:[]))};
}
let num=1n,den=1n,count=0;
for(let p=19;p<=251;p++){
 let prime=true;for(let d=2;d*d<=p;d++)if(p%d===0){prime=false;break;}
 if(!prime)continue;
 const r=at(p);num*=BigInt(r.best);den*=BigInt(r.individual);count++;
}
if(count!==47||100n*num>=98n*den||at(19).best!==687504990||
   at(19).individual!==689832885||String(at(19).locs)!=="12,12,12")throw Error("certificate");
```