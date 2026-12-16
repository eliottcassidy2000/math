# Distinct fixed probes attain every feasible Sudoku stack distance

In the [343-state stack model](https://github.com/eliottcassidy2000/math/blob/992ffbc68141996d584ddbb02c9cba800805c092/research/sudoku-full-stack-sharp-wrong-reply-and-erasure-budgets.md), a query names one column and three complement partners. [Six adaptive reads for one lie](https://github.com/eliottcassidy2000/math/blob/2fed35df560b77b572bc8b4c0a8b9b4f33392991/research/sudoku-full-stack-six-adaptive-no-rereads.md) do not require repeating a physical query. Here is the full fixed-probe result when repeats are forbidden:

- For distance D=1 the optimum is four.
- For 2≤D≤36 the optimum is unchanged: ceil(3 ceil(3D/2)/2).
- Beyond distance 36 no bank of distinct queries can work.

The cap is physical, not information-theoretic: a swap of two triple marks in the first residue changes only two columns, and among the 27 gauges of each it is hidden whenever the first marker is the third color. Exactly 18 gauges in each of the two changed columns can distinguish it.

## Constructing the optimal distinct bank with equal marginals

Use the counts from the fixed repeated-query construction. For column i and marker m, write t_(i,m) for the number of constant-marker m gauges that would have been taken there, and d_(i,m)=n_i−t_(i,m), where n_i is that column's total number of queries. Replace them by a subset of distinct triples of gauges whose **three** coordinate marginals are all t_(i,1),t_(i,2),t_(i,3). Such a replacement preserves the lower bound on distance: in any changed fiber, if its two two-bit labels have nonzero XOR displacement m (in the alphabet's usual Klein-four coordinates), an orbit collision requires the physical gauge marker in that fiber to be m. Thus at least d_(i,m) queries distinguish the changed column, regardless of the other markers. If exactly two columns change, choose the same changed fiber in both; it has the same m in both because the stack conservation law forces a swap. The old inequality d_(i,m)+d_(j,m)≥D applies. If all three columns change, use the old sum of row minima. This proves the claimed distance.

For completeness, the following finite construction finds the equal marginals at all required distances. A subset of cyclic rotation orbits of gauge triples always has equal marginals. There are eleven orbits, so 2^11 small cases suffice to tabulate every needed vector. Distinctness is automatic and the recipe supplies the actual queries, not just their count. The lower bound from the marker swap still holds with distinct reads. Truthful distance one uses the four distinct queries in the [truthful result](https://github.com/eliottcassidy2000/math/blob/b3ff2520f85e51d0ce5fb1182b9006b54ea851d2/research/sudoku-stack-full-tiling-three-adaptive-four-fixed.md).

~~~js
const orbits=[];
for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++){
 const v=9*i+3*j+k, cyc=[v,9*j+3*k+i,9*k+3*i+j];
 if(v===Math.min(...cyc))orbits.push([...new Set(cyc)]);
}
const profiles=new Map();
for(let m=0;m<1<<orbits.length;m++){
 const G=orbits.flatMap((o,i)=>(m>>i&1)?o:[]);
 const b=[0,0,0];for(const x of G)b[Math.floor(x/9)]++;
 profiles.set(b.join(),G);
}
function bank(D){
 if(D===1)return [0,1,42,79];
 const k=D>>1,d=Array.from({length:3},()=>Array(3).fill(k+(D%2)));
 if(!(D%2)&&k%2)[d[0][0],d[1][0],d[2][0]]=[k-1,k+1,k+1];
 if(D%2){
   if(k%2)d[0][0]=d[0][1]=k;
   else for(let i=0;i<3;i++)d[i][i]=k;
 }
 return d.flatMap((r,i)=>{
   const ni=r.reduce((a,b)=>a+b,0)/2;
   const G=profiles.get(r.map(x=>ni-x).join());
   if(!G)throw Error('missing marginal at '+D);
   return G.map(x=>27*i+x);
 });
}
for(let D=2;D<=36;D++){
 const G=bank(D);
 if(G.length!==Math.ceil(3*Math.ceil(3*D/2)/2)||new Set(G).size!==G.length)
   throw Error('wrong bank at '+D);
}
~~~

In particular all 81 distinct reports attain distance 36; at most 17 wrong answers can be corrected without erasures. This is an exact fixed reconstruction result for the stack multiset shadow, not an adaptive multi-lie optimum or a solver runtime claim.
