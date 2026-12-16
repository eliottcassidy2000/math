# Two different two-batch openings on one isometric four-world family

In [Lagrange’s four-world family](https://github.com/eliottcassidy2000/abstract-structures/blob/13374897c81270dbfdda60a9dcf790ea5ad114f9/abstract-concepts/four-world-equal-hamming-geometry-unbounded-read-gap.md), with t false reports and 0≤s≤t, the baseline is all zero. There are s flags shared by three rivals, b=t−s flags for each pair of rivals, s+1 flags private to each rival, and t−s irrelevant constant flags. Distances, total stock and fixed depths come from the linked source. The target is baseline versus any rival. The results here are **exact for the two specified first batches**, with an optimal fixed tail for each possible first reply. We do not claim that either is globally optimal over all first batches.

## Opening 1: all shared and pair flags

The exact total is
```
3t+2 + max(0, s+1 − 6 max(0,t−2s)).
```
This extends the s=0 strategy, but it becomes *as expensive as the fixed bank* at s≥t/2.

To prove it, let c be the reported ones on the central flags and let o_i be reported ones in the pair that omits rival i. Put O=Σ o_i and w=c+O. If w>t, we already know the answer is nonbaseline. Otherwise rival i remains possible exactly when w−2o_i≥b, and the only remaining distinguishing flags against that rival are its private ones. Exact pair separation in the tail takes s+1−2o_i of those flags for each live rival: the two remaining lie budgets sum to s−2o_i. The terms are positive since viability gives 2o_i≤s. Two rivals can attain a combined demand of 2(s+1), by reporting one on every shared flag and every flag of their shared pair. If all three rivals survive, the cost is 3(s+1)−2O. The least O with all three alive is 3 max(0,t−2s) if that many ones are feasible: use c=s and distribute O evenly among the three pair types. Necessity follows from max o_i≥ceil(O/3). Feasibility is O≤t−s. When it fails, the displayed formula already selects the two-rival branch. Add the opening size 3t−2s.

## Opening 2: hold the core back, preload one rival

Call the rivals A,B,C. Open with all b flags in each of AC and BC, and k private flags of C, where
```
k = max(0, 2s−t+1, ceil((5s−2t+1)/3)).
```
The exact total for this opening is **3t+2+k**. In particular for t=2n,s=n this beats opening 1 and the fixed bank by **floor(2(n+1)/3)**. For example t=12,s=6 costs 41 instead of 45. Both openings are inside the same physical bank, with not one added flag.

Let x,y,z be the reported ones in AC, BC and the private C opening, and w=x+y+z≤t. Take all s shared flags in the second batch when it is needed. After accounting for those flags, A and B need at most the positive parts of t+1−2(y+z), t+1−2(x+z), respectively (zero if already ruled out). Call these a₁,a₂. The shared AB group lets us pay for both at once on up to b flags, so their total tail spend is max(a₁,a₂,a₁+a₂−b); the remaining one-rival requirements fit the available private flags. If C remains viable it needs exactly s+1−k more flags after the shared block, and its viability implies w≥t−2s+k≥1. In this case the A,B cost is at most max(t+1,t+s+2−2w), saving at least min(s+1,2w) compared with t+s+2. The choice of k guarantees 2w≥s+1−k, paying for all of C’s remaining demand. If C is dead, just use the t+s+2 bound. Adding 2b+k+s gives 3t+2+k. For sharpness at this specified opening, the all-zero first transcript keeps A and B, rules out C, and forces their full tail budget s+t+s+2 by the ordinary two-rival distance inequalities: use all s shared flags to minimize the total, and at most b AB flags. This proves the exact cost without optimizing over unrelated adaptive policies.

The replay evaluates each opening directly over all grouped first reports for t≤40. This is an abstract named-flag model, not a primality claim about Gilbreath.

```js
function price(t,s){
 const b=t-s, d=Math.max(0,t-2*s), k=Math.max(0,2*s-t+1,Math.ceil((5*s-2*t+1)/3));
 if(k>s+1)throw Error("private inventory");
 let all=0,mixed=0;
 for(let c=0;c<=s;c++)for(let x=0;x<=b;x++)for(let y=0;y<=b;y++)for(let z=0;z<=b;z++){
   const w=c+x+y+z;if(w>t)continue;
   const need=[x,y,z].reduce((n,o)=>n+(w-2*o>=b?s+1-2*o:0),0);
   all=Math.max(all,need);
 }
 for(let x=0;x<=b;x++)for(let y=0;y<=b;y++)for(let z=0;z<=k;z++){
   const w=x+y+z;if(w>t)continue;
   const a=b+w-2*x<=t?Math.max(0,t+1-2*(y+z)):0;
   const v=b+w-2*y<=t?Math.max(0,t+1-2*(x+z)):0;
   const c=2*b+k-w<=t?s+1-k:0;
   if(a||v||c)mixed=Math.max(mixed,s+Math.max(a,v,a+v-b)+c);
 }
 if(all!==2*(s+1)+Math.max(0,s+1-6*d)||mixed!==t+s+2+s)throw Error([t,s,all,mixed]);
 return [s+3*b+all,2*b+k+mixed];
}
for(let t=1;t<=40;t++)for(let s=0;s<=t;s++)price(t,s);
if(price(12,6).join()!=="45,41")throw Error("half point");

```
