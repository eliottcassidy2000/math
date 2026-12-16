# The all-affected 36-link boundary narrows to 26 odd unicyclic supports

**Status update:** the stronger [support-spectrum obstruction](https://github.com/eliottcassidy2000/math/blob/df51beaaf69638d0a542bbaa258350e6674f3f05/research/ramanujan_moore57_balanced_mixing_floor_thirty_nine.md) excludes the 36-link case entirely. The 26 below survive this census alone, not that later obstruction. The parity-refined comparison rank and named common-neighbor core remain reusable at higher budgets.

**Conditional on a degree-57 Moore graph, balanced marks and exactly 36 mixed links affecting all 57 branches.** After the [exceptional-component census](https://github.com/eliottcassidy2000/math/blob/4825a94ed6d05c01d3bd3c9122c01c5bfb309fa2/research/moore57-36-seam-all-affected-rank-census.md), only one exceptional component remains possible: an odd unicyclic graph on 15 vertices. A named common-neighbor core test, then a parity refinement of the comparison rank, leaves **26** unlabeled support graphs: **24 with a triangle and two with a pentagon**. Neither type is asserted realizable.

## Remove the smaller cyclic components

Continue the [compression notation](moore57-all-affected-thirty-one-mixed-links-impossible.md): A is the marked adjacency, G=56I−A−A², and isolated mixed pairs have common G-eigenvalue g>0. The clean sign matrix from the q isolated vertices to any exceptional component has its rows in the g-eigenspace. Its columns have norm sqrt(q) and pair products bounded in magnitude by 56−q. When q>28 any two are nonparallel, and any three are independent: if two nonparallel sign vectors x,y span a third, signs give |a+b|=|a−b|=1 for the coefficients, hence the third is parallel to one of the first two. In a tree G has no interaction across the two shores. Thus either exceptional tree on three or four vertices would have G=gI on both shores, since each shore has at most three vertices. But an edge at a leaf already spends g there, overpaying its neighbor's total g as soon as the neighbor has another mixed edge. This removes the 13- and 14-vertex cyclic cases, all of which require one of those small trees in the census. The [four-by-thirteen tree was independently excluded](https://github.com/eliottcassidy2000/math/blob/118ad0848d1610fc0d4efd4ab2a66e7791bd8eb3/research/ramanujan_moore57_all_affected_36_tree_spectral_veto.md).

## Forty-two sign comparisons: an extra parity bit

The remaining 15-vertex exceptional component has q=42. Correlations have absolute value at most 14 as before, and in fact at most 12. If equality 14 held at two endpoints, the 14 remaining routes would all align the sign lines with the same sign as the direct route. Orient that sign to be positive, and put w equal to the first endpoint word and the negative of the other. Then z=(B+I)w (here B is *full leaf adjacency on separately centered spaces*) is supported on isolated-pair branches, with 28 nonzero marked lines. But Bz=56w, and at the mixed partner of any nonzero coordinate the corresponding block has a nonzero perpendicular component; all other incoming links from isolated vertices are clean and cannot cancel it. Contradiction.

For n columns their Gram trace is 42n. If two sign columns have the same parity of the number of minus signs, their Hamming distance is even, so their inner product is 2 mod 4 and has absolute value at most 10. For opposite parity use 12. Thus for n=14,
```
    rank >= (14*42)^2 / (14*42^2 + 2*(42*10^2 + 49*12^2)) > 7.
```
Here 42 is the minimum number of same-parity unordered pairs, attained by a 7+7 split. The same bound with a 7+8 split gives rank at least eight for n=15. For the bipartite calculation below, the weaker rank bound ceil(n*42²/(42²+(n−1)*12²)) suffices, together with independence of up to four columns (strict Gram diagonal dominance, 42>3·12).

## Support and trace vetoes

Let K=G−gI on the 15 exceptional vertices. Its off-diagonal support lies in the graph that joins two vertices sharing a mixed neighbor (if they are adjacent in the mixed graph, still include them when they have a common neighbor). Every nonzero row of K yields a dependence of the comparison columns. Any four columns are independent, so such a row has at least four nonzero off-diagonal entries. Its support is consequently contained in the **4-core of the common-neighbor graph**.

The perpendicular rank r of the g-space is odd, because the irreducible rational quadratic on the g-space makes its dimension even. The exceptional trace charge must be at least 57/2. On a support s of nonzero rows it is at most r/2+sqrt(r(s−r)(s−1)), by the [centered trace bound](https://github.com/eliottcassidy2000/math/blob/bf248a5ddc07e057307e45f54a40d0fceacb4072/research/moore57-balanced-halves-no-clean-branch-at-least-35.md). For s≤13 even the unconstrained maximum over r is below 57/2. For s=14 the parity-rank bound just proved gives r≤6, hence r≤5 since it is odd, again below 57/2. Thus **all 15 vertices must lie in the 4-core**.

If the component is bipartite, G separates by its shores, each of size at least two. Apply the same centered trace bound to each shore separately, with its perpendicular rank capped by the ordinary comparison rank bound above. For the smaller shore sizes 2,…,7 the resulting upper bounds on the combined charge, rounded up to integers, are 26,23,19,22,19,19. None reaches 57/2. Thus the unique cycle is odd.

## Exact graph census

A connected labeled or unlabeled unicyclic graph is a cycle with one rooted tree attached per cycle vertex. The following reproducible census generates unordered rooted trees by multisets of smaller trees, identifies cycle rotations and reversal, then keeps graphs where all 15 vertices have at least four neighbors in the common-neighbor graph. The latter degree test is equivalent to having all 15 lie in its 4-core.
~~~js
const T=Array.from({length:14},()=>[]);
T[1]=["()"];
for(let n=2;n<=13;n++){
 const bank=T.flatMap((a,i)=>i<n?a.map(w=>[i,w]):[]).sort((u,v)=>u[1]<v[1]?-1:u[1]>v[1]?1:0);
 function trees(rem,j,w){
   if(!rem){T[n].push("("+w+")");return}
   for(let k=j;k<bank.length;k++){
     const [d,s]=bank[k]; if(d<=rem)trees(rem-d,k,w+s);
   }
 }
 trees(n-1,0,"");
}
const counts=[];
for(let l=3;l<=15;l+=2){
 let total=0,good=0;
 function cycles(rem,a){
   const t=l-a.length;
   if(t){
     for(let n=1;n<=rem-t+1;n++)for(const w of T[n]??[])cycles(rem-n,[...a,w]);
     return;
   }
   if(rem)return;
   const key=a.join("/");
   for(let o=0;o<l;o++)for(const q of [-1,1])
      if(Array.from({length:l},(_,i)=>a[(o+q*i+l)%l]).join("/")<key)return;
   total++;
   const G=Array.from({length:15},()=>[]),roots=[];let next=0;
   function edge(i,j){G[i].push(j);G[j].push(i);}
   for(const w of a){
     roots.push(next); const st=[];
     for(const c of w)if(c==="("){
       if(st.length)edge(next,st.at(-1));
       st.push(next++);
     } else st.pop();
   }
   for(let i=0;i<l;i++)edge(roots[i],roots[(i+1)%l]);
   if(G.every((v,i)=>new Set(v.flatMap(j=>G[j]).filter(j=>j!==i)).size>=4))good++;
 }
 cycles(15,[]);
 counts.push([l,total,good]);
}
console.log(counts);
~~~
The surviving counts by cycle length 3,5,7,9,11,13,15 are 24,2,0,0,0,0,0. These necessary tests do not assert any of the 26 supports has actual slot transports.
