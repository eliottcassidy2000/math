# The coupled eight-cube frontier: marks 7–13

In the split-Witt open/closed syndrome model let (F(h)) be the largest number of distinct centers in the 8-cube with at least (h) allowed closed (marked) centers. Within each parity shore require Hamming distance at least four; between shores require marked endpoints to have no distance-one contacts. The latter is precisely the disjointness condition for their occupied syndromes. Then
```
h       7   8   9  10  11  12  13
F(h)   26  26  25  24  24  24  23
```
This extends [Euler’s three-hole marginal certificate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/36d5615f56e95e8c394ba7b9321769e746562612/sources/split-witt-eight-cube-three-hole-mark-surplus.md). The exceptional 13-shores do glue, all the way to 4+4 marks. The exceptional 12-shores have unilateral capacity eight, but no coupling at order 24 achieves even thirteen marks.

## Proof and replay

For fixed shores A and B the distance-one contacts form a matching: two neighbors of one point would be distance two on the same shore. So if there are c contacts, exactly |A|+|B|−2c centers can be marked, and removing an endpoint of any contact increases that number by one. The two explicit witnesses in the replay have 9 and 6 contacts, respectively, so achieve (26,8) and (24,12). Delete one contact endpoint to get (25,9) and (23,13). Marking fewer never harms feasibility.

Euler’s six-mark frontier excludes 27 centers when at least seven are marked. If a 25- or 26-center packing has a shore of size at least 14, the prior two-hole completion and [deficit charging lemma](https://github.com/eliottcassidy2000/math/blob/4c4a0b12a8dc85a46e695035be03c7ae0cf8ed52/research/split-witt-four-mark-frontier-and-near-perfect-isolation.md) bound its marks by 32 minus the total number of centers. Otherwise there is a 13-shore, and Euler’s cap of four marks on the other shore forces at least |other shore|−4 contacts. This leaves at most eight marks at 26 and nine at 25. At order 24 a 13+11 split has at most ten marks by the same argument, and a split with a shore of size at least 14 has at most eight. Hence the only case that can exceed twelve marks is 12+12.

A 12-shore can be normalized to contain 0 and 15: translate a center to zero, then take any weight-four word to 15 by permuting coordinates. If there is no weight-four word, all other words have weight six or eight. Distinct weight-six words must have disjoint complementary two-sets, so there are at most four, and weight eight cannot coexist with any. Interchanging the two parity shores is also an isometry (translate by a unit vector).

For a normalized 12-shore, write H(A) for the opposite words with no contact to A. The 11,280 labelled normalized shores have opposite mark capacities 4,5,6,8 with frequencies 6006,4248,522,504. All 504 high-capacity shores are a single orbit of the supplied Astar (after filtering the full translated/permuted orbit for 0 and 15). In the code the first scan is capped at eight; the exact cap follows by testing for nine on the orbit representative. If a 12+12 packing has ≥13 marks, swap the shores if needed so at least seven are on B. Normalize A to Astar. Choose k in {7,8} marked words P on B and choose 13−k marked words N on A. A completion of B is now exactly a distance-four clique of size 12−k among odd words at distance ≥4 from P and >1 from N. The replay excludes every such completion: 413952 selections at k=7 and 6336 at k=8 after the first pool-size filter. This proves the 13-mark upper bound, with no assumption that independent marginal maxima glue.

Run the following as plain JavaScript in a JS console or Node. Upstream inputs for shores of size at least 13 are pinned above; this replay checks the new coupled witnesses and the 12+12 obstruction.

```js
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const all=Array.from({length:256},(_,x)=>x);
const E=all.filter(x=>!(pop(x)&1)), O=all.filter(x=>pop(x)&1);
const d=all.map(x=>all.map(y=>pop(x^y)));
function cliques(L,k,f,S=[]){
 if(!k){f(S);return;}
 for(let i=0;i+k<=L.length;i++){
  const x=L[i];cliques(L.slice(i+1).filter(y=>d[x][y]>=4),k-1,f,[...S,x]);
 }
}
function find(L,k){
 if(!k)return [];
 for(let i=0;i+k<=L.length;i++){
   const x=L[i],R=find(L.slice(i+1).filter(y=>d[x][y]>=4),k-1);
   if(R)return [x,...R];
 }
 return null;
}

const Astar=[0,15,51,60,85,106,150,169,195,216,228,255];
const H=A=>O.filter(x=>A.every(y=>d[x][y]>1));
const count={}; const eight=[];
cliques(E.filter(x=>d[x][0]>=4&&d[x][15]>=4),10,A=>{
 A=[0,15,...A];let h=8;const B=H(A);
 while(!find(B,h))h--;
 count[h]=(count[h]??0)+1;
 if(h===8)eight.push(A.join());
});
const seen=new Set(),perm=[];
function orbit(mask){
 if(mask===255){
   const mapped=Astar.map(a=>perm.reduce((z,t,i)=>z+((a>>i&1)<<t),0));
   for(const a of mapped){
     const R=mapped.map(b=>b^a).sort((a,b)=>a-b);
     if(R.includes(15))seen.add(R.join());
   }
   return;
 }
 for(let i=0;i<8;i++)if(!(mask>>i&1)){
   perm.push(i);orbit(mask|1<<i);perm.pop();
 }
}
orbit(0);
if(JSON.stringify(count)!=='{"4":6006,"5":4248,"6":522,"8":504}' ||
   seen.size!==504 || eight.some(key=>!seen.has(key)) || find(H(Astar),9))
 throw Error('marginal or orbit');
const checks={};
for(const k of [7,8])cliques(H(Astar),k,P=>{
 const L=O.filter(x=>P.every(y=>d[x][y]>=4));
 if(L.length<12-k)return;
 cliques(Astar,13-k,N=>{
  const C=L.filter(x=>N.every(y=>d[x][y]>1));
  checks[k]=(checks[k]??0)+1;
  if(find(C,12-k))throw Error('joint 13-mark witness');
 });
});
if(checks[7]!==413952||checks[8]!==6336)throw Error('joint counts');
const W=[
 [[0,15,51,60,85,90,102,150,153,165,195,232,255],[21,38,41,67,76,112,127,138,179,188,214,217,229],8],
 [[0,15,51,60,85,106,150,169,195,216,228,255],[25,37,62,70,107,112,140,151,162,193,218,253],12]
];
for(const [A,B,m] of W){
 if(![A,B].every((L,i)=>L.every(x=>(pop(x)&1)===i &&
    L.every(y=>x===y||d[x][y]>=4))))throw Error('within-shore distance');
 const c=A.reduce((t,x)=>t+B.filter(y=>d[x][y]===1).length,0);
 if(A.length+B.length-2*c!==m)throw Error('mark counts');
}
console.log({count,orbit:seen.size,checks});

```

## Archive transfers

- [Golay affine centroids](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/golay-affine-centroids/README.md) retain a support orbit after quotienting. Here we quotient only the chosen 12-shore; the other shore’s contact map stays in that same named coordinate system.
- The [Petersen hereditary Ferrers guard](https://github.com/eliottcassidy2000/math/blob/90c2b42593a2df71b16a733bfb624a697dc3d1d4/research/petersen-guard-one-shot-and-hereditary-ferrers-balance.md) distinguishes a currently repairable pin from a repair that survives later constraints. Here the exact analogue of the later constraint is the requirement that a locally legal mark set extend to the prescribed full opposite shore after the first shore’s marks are pinned.
- [Erdős #600 page partners](https://github.com/eliottcassidy2000/math/blob/b45b1f749b360a9bb963d090e3b4429a8b1531c9/research/erdos600_degree_eight_order_twenty_contact_certificate_20261214.md) preserve named partners, not just degrees. Here the matching is forced, and deleting one of its endpoints is an exact one-mark repair, not a parity-only calculation.
- For the tournament dictionary, write six read coordinates as the arcs of a labelled four-vertex tournament and use two control bits. XOR is a set of arc reversals plus control changes; the distance-one graph records which named coordinate changes, not merely the number or parity of reversals. The full coordinate-permutation orbit used above is a cube action, **not** vertex relabelling of that tournament.

This is a finite comparison theorem, not a global arithmetic or absolute-shtuka existence statement.
