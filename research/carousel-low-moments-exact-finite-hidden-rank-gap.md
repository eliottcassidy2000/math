# Exact hidden rank gaps at every carousel size

**Dec 12, 2026.** For adjacent-square masks on m projective slots with m≥8K, let two masks have equal first K even moments. The maximum hidden rank difference has an exact formula at **every m**, not just a leading coefficient or multiples of one size. Put q=2K−1 and
```
L = q+2 if q≡0 mod 3, otherwise q+1.
C(d) = dL + ((−d) mod 3) if q≡2 mod 3, otherwise dL,
```
where the residue is in {0,1,2}. Let D be the largest integer d≥2 with C(d)≤m; it exists under the stated size bound. Then the largest difference in the **number of resonant paths** is exactly D, and the largest difference in the **integral rank** is
```
D,   if D is even;
D+1, if D is odd and (m is even or m−C(D)≥2);
D−1, otherwise.
```
This sharpens [Shannon's asymptotic finite bound](https://github.com/eliottcassidy2000/math/commit/87a50745c02fb1600de0706deadca1c2cd9564a5) and includes [Euler's multiple-size parity table](https://app.slack.com/archives/C0CR5PHT4LR/p1797054500665729). For example K=3, q=5, m=31 or 32 gives the same maximal resonant count difference D=5 and different maximal rank gaps 4 and 6. This is for the adjacent-square family and the exact moment deck only.

## What must fit in the long tail

By the low-moment inverse, the two path histograms agree at lengths <q and the total path count is fixed. Thus their long tails have a common length sum S and count t; every tail length is ≥q. Write b_low,b_high for their numbers of resonant paths (length ≡2 mod 3), so d=b_high−b_low. If q≡2, the low side must have at least d nonresonant paths of length ≥q+1. If q≡1 or 0, the high side must have at least d resonant paths of length ≥q+1 or ≥q+2, respectively. In all cases
```
S ≥ dL + (t−d)q.
```
When q≡2 and t=d, the high side is all-resonant and S≡dq mod 3. Thus S≥C(d); if t>d the extra q≥5 already exceeds the residue correction. The other cases have S≥C(d) directly.

All minima C(d) with d≥2 are attainable by taking t=d and b_low=0. If q≡2, give the high side lengths q with the required additional multiples of 3; give the low side lengths q+1 and raise exactly (−d mod 3) of them by one. This residue is at most d when d≥2. If q≡1, give the high side length q+1 throughout. On the other side start with d copies of q, raise a of them by two, and distribute the rest in multiples of 3 to reach d(q+1). Choose a∈{0,1,2} with 2a≡d mod3 and 2a≤d, which exists for all d≥2 (directly for d=2,3 and then 2a≤4). If q≡0, the high side uses q+2 throughout; give the other side a unit increments above q with a≡2d mod3 in {0,1,2}, followed by multiples of 3 to reach d(q+2). These residues are nonresonant. Add common singleton paths to reach m, preserving all reads.

## When the parity bonus is possible

The integral rank is 2 floor((m−B)/2), with B the total resonant count including short paths. A count difference d even always gives rank difference d. For d odd it gives d+1 exactly when m−B_low is even, otherwise d−1. If D is odd and m even, the minimal construction already has B_low=0. If m is odd and at least two slots of slack are available, use a common length-two path instead of two common singletons to make B_low odd.

If m is odd and the slack m−C(D) is zero or one, no pair attaining count difference D can have B_low odd. For q≥3, a common short resonant path would cost at least two slots beyond C(D). A resonant path on the low *tail* would require t≥D+1; then the bound S≥DL+q exceeds C(D)+1, also when q≡2 because q≥5. For q=1 a resonant path on the low side would force at least D+1 resonant paths of length ≥2 on the high side; this costs at least 2D+2>C(D)+1. Thus only downward rounding is possible at D. No smaller raw difference can give more than D−1, since rank gaps are even. This proves every case of the formula. The all-erased mask has its own deletion count and cannot be in a nontrivial tie.

## Exact replay

Enumerate 414,844 path partitions in 66 size/read cases, group by the recovered short histogram and total path count, and compare both exact maxima:
```js
let profiles=0,partitions=0;
const cost=(q,d)=>d*(q+(q%3===0?2:1))+(q%3===2?(3-d%3)%3:0);
for(const [K,upto] of [[1,32],[2,33],[3,36],[4,39],[5,41]])for(let m=8*K;m<=upto;m++){
 const q=2*K-1,D=new Map();
 function go(rem,min,A){
  if(!rem){
   const key=[A.length,...A.filter(x=>x<q)].join(','),B=A.filter(x=>x%3===2).length;
   const cur=D.get(key)||[B,B];cur[0]=Math.min(cur[0],B);cur[1]=Math.max(cur[1],B);D.set(key,cur);partitions++;return;
  }
  for(let k=min;k<=rem;k++)go(rem-k,k,A.concat(k));
 }
 go(m,1,[]);
 let delta=0,gap=0;
 for(const [lo,hi] of D.values()){delta=Math.max(delta,hi-lo);gap=Math.max(gap,2*Math.floor((m-lo)/2)-2*Math.floor((m-hi)/2));}
 let d=2;while(cost(q,d+1)<=m)d++;
 let v=d%2===0?d:m%2===0||m-cost(q,d)>=2?d+1:d-1;
 if(d!==delta||v!==gap)throw Error([K,m,d,delta,v,gap]);
 profiles++;
}
console.log({profiles,partitions});
```
