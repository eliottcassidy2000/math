# A marked tetrahedron supports a cyclic wing quotient; full pentagon symmetry does not

2026-12-12. The exact advance is a finite symmetry restriction on the [no-transitive-triangle wing quotient for #592](https://github.com/eliottcassidy2000/math/blob/1d5ef359aa7d61aea2c96c27a310583f89cd5f63/05-knowledge/results/shannon_erdos592_ultrafilter_wing_halfgraph_exact_rigidity_20261212.md). It neither identifies the quotient of Darby's actual wings nor settles the ordinal problem.

## Pair of pants as a multiplication test

For a finite group G and S⊂G not containing 1, put g→gs for s∈S. The digraph can have two opposite arcs; no transitive triangle is exactly the condition **SS∩S=∅**. Translate a possible triangle to vertices 1,a,ab. The three boundary labels of the corresponding pair-of-pants relation are a,b,(ab)^−1. A cyclic triangle instead occurs if some a,b∈S have (ab)^−1∈S. Thus discarding the boundary inversion changes the test. Left translations always preserve the digraph; requiring also all right translations is exactly conjugacy invariance of S.

**On A4, the only nonempty conjugacy-invariant choices are the two nonidentity cosets of the Klein four subgroup.** Each is product-free because multiplication adds coset labels 1+1=2 or 2+2=1 in C3. The union of both fails, and the involution class contains a product of distinct involutions in that class. These two digraphs are the two cyclic orientations of the complete three-partite graph with parts of size four. They admit the strict half-graph wing realization of the quotient theorem.

**On A5, no nonempty conjugacy-invariant choice survives.** Each of its nonidentity classes already contains a forbidden product. The class sizes and numbers of ordered products internal to the class are (15,30) for involutions, (20,140) for 3-cycles, and (12,60) for each of the two 5-cycle classes. Thus there is no way to restore full conjugation symmetry by mixing classes. At the strongest possible proper subgroup of conjugation symmetries, one marked site, the answer changes back: under the point stabilizer A4 the only nonempty choices are again its two four-element 3-cycle classes. Indeed the four 12-element marked orbits off that stabilizer each already have forbidden products (36,60,60,24); the three involutions in the stabilizer still fail. The group A5 still acts by left translations in this marked construction. It is the *right* symmetry that must drop to a marked A4. Maximality in order follows since a proper subgroup of index <5 would give a faithful action of simple A5 on fewer than five sites.

This is a restriction on a particular construction of a quotient. Even an edgeless quotient may hide actual thin edges, so the result is not an independent-set lift.

## What the three-to-five gluing preserves

Two 3-cycles with two sites in common can give (123)(124), of order 2, and generate the tetrahedral A4 on four ports. Sharing one site instead gives (123)(345)=(12345), of order 5, and generates A5 on five ports. These are the (3,3,2) and (3,3,5) boundary images; the second list is not the standard spherical (2,3,5) presentation. In contrast, independent cyclic rotations of the three children of each depth-d ternary address node form an iterated wreath product of C3 of order 3^((3^d−1)/2). That recursion has no 5-torsion. The new 5-torsion comes from overlapping ports, not from increasing the depth. The [Berggren/Moore archive](https://github.com/eliottcassidy2000/math/blob/47fa29e8a1d96fa028663a62976ebfbd5ed27c1f/05-knowledge/results/nested_bucket_ternary_moore_cover_berggren_20261208.md) similarly separates the degree-four address tree from each degree-two odd cycle in its covering tower; neither construction here is a new Moore graph.

Neither A4 nor A5 acts faithfully by automorphisms of one tournament on the ports. A nonidentity involution would swap the endpoints of an edge. But they act on small *families* of labelled orientations:
- Three cyclic children and a dominating apex have stabilizer C3 in A4, giving a four-state orbit, the marked tetrahedral vertices.
- The cyclic pentagon tournament has stabilizer C5 in A5, giving a twelve-state orbit. This minimum is sharp for every orbit of five-port tournaments: a stabilizer has odd order; a hypothetical order-15 subgroup would normalize its unique 5-Sylow, whose normalizer in A5 has order ten. Reversal pairs the twelve states over the six Sylow-5 axes (A5/D10). These are the twelve vertex and six antipodal-axis counts in the rotational icosahedral action.
- The Petersen vertices are the **ten** 2-subsets of the five ports. There is no A5-equivariant map from the twelve oriented pentagon states to those ten vertices: C5 fixes no 2-subset. A marked pair is extra data, not a quotient that can be silently forgotten. There are two orbits of state-plus-pair flags, each of size sixty, according as the pair is a side or a diagonal of the marked pentagon, since its C5 stabilizer acts freely on each of those five choices.

## Arithmetic controls on the 89 comparison

The [Golay centroid fiber](https://github.com/eliottcassidy2000/math/blob/47fa29e8a1d96fa028663a62976ebfbd5ed27c1f/05-knowledge/results/heraclitus_golay23_centroid_89_and_collatz_ghost_primes_20261212.md) has a visible order-11 point stabilizer in the affine group of order 23·11, not a 5-torsion stabilizer. A finite-field check distinguishes that from the geometric order-five test. In PSL2(F_p), p>5, order 5 is split for p=1 mod 5, nonsplit for p=−1 mod 5, absent otherwise: use the multiplicative group of F_p for eigenvalues in the base field, the norm-one group in F_(p²) for a conjugate eigenvalue pair, and note that dividing by {±1} does not change odd-order torsion. The table also compares the integer lifts 89 and −11 of the same mod-100 residue.
```
p       11      23      31      101      103      107      109
5       split   absent  split   split    absent   absent   nonsplit
χ(89)   +       −       −       −        −        +        +
χ(−11)  0       +       +       −        +        −        −
```
Thus the prime quartet does not see a single quadratic or 5-torsion type. The mod-100 coincidence does not license exchanging the two lifts at these field primes. In particular the three period-five branch aliases (11,23,31) do not even share this order-five test on the associated projective lines. These checks keep the [actual 89/23 tape clock and overlap](https://github.com/eliottcassidy2000/math/blob/3646ec9c60166907c62eb2d6992e3de9d43495cd/05-knowledge/results/euclid_gilbreath89_golay23_clock_and_paley_overlap_20261212.md) separate from the finite group gluing.

## Replay

```js
const id=n=>Array.from({length:n},(_,i)=>i);
const mul=(a,b)=>b.map(i=>a[i]),key=a=>a.join(",");
const inv=a=>id(a.length).map(i=>a.indexOf(i));
function cyc(n,...L){const a=id(n);L.forEach((i,j)=>a[i-1]=L[(j+1)%L.length]-1);return a;}
function gen(n,...g){const a=[id(n)], seen=new Set(a.map(key));
 for(let i=0;i<a.length;i++)for(const b of g){const p=mul(a[i],b),z=key(p);if(!seen.has(z)){seen.add(z);a.push(p);}}return a;}
function classes(G,R){
 const seen=new Set(),parts=[];
 for(const r of R){if(seen.has(key(r)))continue;const D=new Map(G.map(g=>mul(mul(g,r),inv(g))).map(a=>[key(a),a]));
   for(const k of D.keys())seen.add(k);
   let count=0, witness;
   for(const a of D.values())for(const b of D.values()){const c=mul(a,b);if(D.has(key(c))){count++;witness=[a,b,c];}}
   parts.push({size:D.size,count,witness});
 }
 return parts;
}
const a=cyc(4,1,2,3),b=cyc(4,1,2,4),x=cyc(5,1,2,3),y=cyc(5,3,4,5);
const A=gen(4,a,b),G=gen(5,x,y);
const C4=classes(A,A),C5=classes(G,G);
const tor=(p)=>p%5===1?"split":p%5===4?"nonsplit":"absent";
function leg(n,p){n=(n%p+p)%p;if(!n)return 0;for(let x=1;x<p;x++)if(x*x%p===n)return 1;return -1;}
const audit=[11,23,31,101,103,107,109].map(p=>[p,tor(p),leg(89,p),leg(-11,p)]);

function conn(G,K){
 const keys=new Map(G.map((a,i)=>[key(a),i])), seen=new Set([key(G[0])]),parts=[];
 for(const a of G){if(seen.has(key(a)))continue;
  const D=new Set(K.map(k=>key(mul(mul(k,a),inv(k)))));
  for(const k of D)seen.add(k);parts.push([...D].map(k=>keys.get(k)));
 }
 const prod=G.map(a=>G.map(b=>keys.get(key(mul(a,b))))),invs=G.map(a=>keys.get(key(inv(a))));
 let best=0, num=0, exact=[],cycBest=0,cycNum=0;
 for(let m=1;m<2**parts.length;m++){
  const J=parts.flatMap((p,i)=>(m>>i&1)?p:[]),S=new Set(J);
  if(J.some(i=>J.some(j=>S.has(prod[i][j]))))continue;
  const cyc=J.some(i=>J.some(j=>S.has(invs[prod[i][j]])));
  if(J.length>best){best=J.length;num=0;exact=[];}
  if(J.length===best){num++;exact.push([m,cyc]);}
  if(cyc&&J.length>cycBest){cycBest=J.length;cycNum=0;}
  if(cyc&&J.length===cycBest)cycNum++;
 }
 return {sizes:parts.map(p=>p.length),best,num,cycBest,cycNum,exact};
}
const K=G.filter(g=>g[4]===4);
console.log({sizes:[A.length,G.length],C4,C5,marked:classes(K,G),choices:conn(G,K),audit});
```
