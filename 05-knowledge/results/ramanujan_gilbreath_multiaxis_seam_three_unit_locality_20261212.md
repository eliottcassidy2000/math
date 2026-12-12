# Three units of slack still force shared-seam locality

Use [Hadamard's multi-axis arm setup](https://github.com/eliottcassidy2000/math/blob/0c2a1ca114f25227344a4e5b6c76b895f2035ed6/05-knowledge/results/hadamard_gilbreath_tensor_multiaxis_seam_one_unit_locality_20261212.md), inside the binary pure-tensor block. The arms vary on the shared axes J and on pairwise disjoint private sets, freezing other coordinates at one background word. Let L be the sum of the individual minimum interior costs for the given off-seam boundary, leaving each seam mask free.

**If the ambient minimum is at most L+3, every minimum fill is chart-local.** This holds for any number of shared axes and arms. Thus one may compute minimum counts by full marked XOR gluing through the first three units of slack. It extends the [two-unit argument](https://github.com/eliottcassidy2000/math/commit/d48999f60c45a03777061db64640e0fed03561e1) beyond the chordless boundary-floor setting.

## Reductions

An exterior transverse line (varying outside J, and not contained in an arm) has at least two exterior points and loses at least half a unit in the random contraction charge. Hence there are at most six such lines. Call their fixed J-words positions, and identify their line types after forgetting J. A type has at most one local point. Write P_s for the XOR of their exterior points at position s. An exterior seam layer, indexed by one exterior private tuple p, has boundary precisely the positions where p appears in P_s. That boundary is nonempty in a minimum and has zero pure-tensor XOR. In particular each exterior tuple occurs at zero or at least three positions in the P_s. A zero-XOR triple of distinct pure flags is a coordinate line: if the first two tensors differ in at least two factors, flattening in one of those factors gives their sum rank two.

[Riemann's transverse-only argument](https://github.com/eliottcassidy2000/math/blob/8e7b937289b2ef68f5636d35684e87fd3da27c69/05-knowledge/results/riemann_gilbreath_tensor_seam_two_unit_locality_20261212.md#the-next-window-a-nonlocal-minimum-at-l3-needs-a-seam-parallel-excursion) shows that any nonempty collection of at most six transverse lines in one position with zero exterior mask admits the four-to-two rectangle shortening. That argument only uses even exterior degrees and the line geometry, so applies to any such collection, not just an ambient fill. In particular there are no used positions with empty P_s in a minimum, and a minimum with no exterior seam lines is already local.

## Uniform mask compression

If all nonempty P_s equal P, let D be their position set. There are at least three positions. Choose a template A of h transverse lines in the smallest position, so h≤2. In every other position replace its old transverse set T by a shortened representation of T XOR A, comparing in the same private grid. The difference has zero exterior boundary and at most six lines. If nonempty, it shortens by at least two by the preceding rectangle result; if empty, use no lines. In either case the new cost at that position is at most |T|, since h≤2.

Now remove the template position's lines and all exterior seam layers. The remaining boundary to restore is D times the local boundary of A, supported at at most h local private tuples. If the minimum seam cost of D is C, copy one such C-fill to each of those tuples. Originally each p in P needed a whole seam fill of D, costing at least |P|C. A single transverse line has at least two exterior points, and the XOR of two distinct such lines also has at least two (their intersection has at most one). Thus |P|≥h, and the modification saves at least h lines. In particular the uniform mask cannot occur in a nonlocal minimum.

If there are only three or four active positions, the mask is uniform. Every exterior seam boundary has size at least three inside their union. Two distinct triples there would leave a zero-XOR pair; a four-set and a contained triple would leave a singleton. Thus it remains to have five or six positions, with only one possible two-line position.

## Classify the raw incidence when every exterior tuple is covered at least three times

In this paragraph count appearances before XOR at a possible two-line position. There are five or six lines, counting repeats across positions. If every covered exterior tuple has raw multiplicity at least three, the only possible type profiles are one type throughout, three copies each of two types, or two copies of A and B and one each of C and D as below.

* If a type has multiplicity at least three, any other type has an exterior point outside it. Such a point must occur on all three remaining lines, if they exist. If two of these lines are distinct, their single common point is the only point all three can share; hence each needs to meet the heavy type at another exterior point. But at most one coordinate line through a point outside a line can meet that line: otherwise this point and two distinct points on that line would be a Hamming distance-one triangle and necessarily collinear. Thus the three remaining lines are all the same type.
* With six occurrences and no triple, the profile (2,2,2) would require three distinct lines meeting pairwise at three distinct exterior points, which is impossible. For (2,1,1,1,1), each of the four single lines needs a triple concurrence outside the double line. Two such triples would share at least two lines, so there is only one such point and all four pass through it. Each then has to meet the double line, again impossible. Six distinct lines are also impossible: take three through any covered exterior point; each needs two other lines at a second exterior point, but a line not through their common point meets at most one of them away from it. The five-occurrence profiles (2,2,1), (2,1,1,1) and five singles extend by one repetition to the already excluded profiles (2,2,2), (3,1,1,1) and (2,1,1,1,1), respectively.
* In (2,2,1,1), each singleton C,D has to meet both doubled types A,B at distinct exterior points, since every point needs two further incidences and the other singleton alone cannot provide them. Then A,B cannot meet: that would create a triangle of coordinate lines with distinct pair intersections. The two points where C,D meet A are distinct by the same point-to-line rule above, and likewise for B. These four intersections are a rectangle. They exhaust the exterior points of all four types, since no other type can provide additional incidences.

One type implies a uniform mask. For two types each repeated three times, both have an exterior point unique to their type. Thus each type's three positions must be a seam line. Replace the entire excursion by a copy of each such seam line at the local point of its type, when it has one. This product replacement is valid even if both types share one exterior tuple or one position: their binary contributions add as before. It uses at most two lines instead of six transverse lines plus exterior seam lines.

In the rectangle profile, the exterior points where C and D meet A have position triples consisting of A's two positions and the one position of C or D. They are genuine triples, since a collision would leave a forbidden singleton exterior mask. Both triples must be seam lines, and they share two positions, so C and D have the **same** position. At that position use the ternary plane identity to replace C+D by A+B plus the other two lines of the plane. These other two lines are local: each contains two local points (the third points of opposite rectangle sides). Now we have two types repeated three times, with at most two extra local lines. The preceding ribbon shortening still strictly saves cost.

## Resolve the only raw-incidence exception

Raw coverage below three is possible only for a single exterior point p, at the intersection of the two distinct lines B,C in the doubled position. It must have multiplicity exactly two and cancels there. Take another exterior point q on B and r on C. Each needs two more raw incidences, and no supporting line can meet both B and C away from p. Hence precisely two of the four remaining lines meet q and two meet r. These exhaust the supports; every such line misses p, and B,C have only the two indicated exterior points.

The two lines supporting q are identical. Otherwise each would need another exterior point and neither B, C nor the other q-line can help at that point. So both r-supporting lines must pass through both of those additional points, which are distinct. This makes the r-support pair identical, but then two distinct lines through q would meet that common r-line, contrary to the point-to-line rule. Symmetrically the r-support pair is identical. Call the two types A,D. Their remaining exterior points must be shared with each other (again neither B nor C can help), giving a single intersection point. Now B,C,A,D are a rectangle, with precisely two exterior points per line. Replace the collocated B+C by A+D plus the two local lines of the plane, and shorten the two resulting three-copy ribbons as before.

This exhausts all nonlocal patterns with at most six transverse lines. No claim is made at L+4, where up to eight such lines may occur. [The top-block retraction](https://github.com/eliottcassidy2000/math/commit/318547e18feb09205f1be1b4d51f98f6244d9934) is separately needed to transfer the pure-tensor conclusion to the full comparison board.

## Small incidence replay

Enumerate raw five- and six-line multisets in four private layouts. Check the allowed raw profiles when all positive degrees are at least three, and the support-of-two exception when two distinct types supply that point. This is a check on the private geometry, not a bound on shared dimension.

```js
for(const [groups,unused] of [[[1,1],0],[[2,1],0],[[1,1,1],0],[[1,1],1]]){
 const n=groups.reduce((s,v)=>s+v,unused),q=3**n,p=Array.from({length:n},(_,i)=>3**i);
 const out=w=>{let z=0,count=0;for(const g of groups){
   let nonzero=false;for(let j=0;j<g;j++,z++)nonzero||=Math.floor(w/p[z])%3!==0;
   count+=Number(nonzero);
 }return count>=2||Math.floor(w/3**z)>0;};
 const A=[];for(let j=0;j<n;j++)for(let w=0;w<q;w++)if(Math.floor(w/p[j])%3===0){
  const E=[w,w+p[j],w+2*p[j]].filter(out);if(E.length>=2)A.push(E);
 }
 const I=new Uint8Array(q), mult=new Uint8Array(A.length);
 const Z=[0,0,0];
 function rec(base,r){
  if(r===0){
   const low=[];for(let x=0;x<q;x++)if(I[x]&&I[x]<3)low.push(x);
   if(low.length>1||low.length===1&&I[low[0]]!==2)return;
   const t=[...mult].filter(Boolean).sort().join("");
   const size=mult.reduce((x,y)=>x+y,0);
   if(!low.length){
    if(![String(size),"33","1122"].includes(t))throw Error("raw degree shape");
    if(t==="1122")Z[0]++;
   } else if(size===6){
    let cover=0;for(let a=0;a<A.length;a++)if(mult[a]&&A[a].includes(low[0]))cover++;
    if(cover!==2)return;
    if(t!=="1122"||[...mult].some((m,i)=>m&&A[i].length!==2))throw Error("exception");
    Z[1]++;
   }
   Z[2]++;
   return;
  }
  for(let i=base;i<A.length;i++){
   mult[i]++;for(const x of A[i])I[x]++;
   rec(i,r-1);
   mult[i]--;for(const x of A[i])I[x]--;
  }
 }
 rec(0,5);rec(0,6);
 console.log({groups,unused,Z});
}

```
