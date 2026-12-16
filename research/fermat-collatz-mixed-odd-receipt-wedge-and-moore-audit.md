# Mixed-odd Collatz receipts: an ordered wedge and a three-route audit

This extends the [same-odd-count tournament receipt compiler](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/05-knowledge/results/collatz_bulk_descent_receipts_square_spine_height_code_20261209.md) and [joint edge dating](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/05-knowledge/results/collatz_joint_viewpoint_tournament_receipts_20261209.md). Keep the legal parity word, its integer carry, and the two named arrival ports. A larger tournament can keep those marks and share subproofs. Its size, triangle census, or Hamilton count cannot supply a missing inequality. We use the shortcut map in [Lagarias's overview](https://arxiv.org/abs/2111.02635).

## An entire cylinder with a smaller starting point but no early retreat

For every integer j≥0,
```
x=512j+411,    y=486j+391,
T^9(x)=729j+587=T(y),    0<y<x.
```
The words are 110111100 and 1 respectively. In the first word the number of odds is six, the carry is 925, and every prefix slope exceeds 1. At j=0 the witnessed prefixes stay above 411, ending at 587 after the ninth step, but the smaller **391** lands at 587 in just one. This is a legitimate least-counterexample descent certificate for the whole cylinder. It does not declare 587 smaller than 411. The three other first-depth strict improvements are (root residue, smaller-start intercept) (487,463), (367,349), and (287,273), all with slopes 512 and 486 and the same one-odd comparison.

Here is the general recipe. Write x=2^t j+r for a fixed legal word with o odds; its landing is z=3^o j+z0. A competing word v of length u and a odds with carry A has candidate seed
```
y=(2^u(3^o j+z0)-A)/3^a.
```
Its exact congruence is 2^u(3^o j+z0) ≡ A mod 3^a. If a≤o, the condition is independent of j; otherwise it fixes one residue of j mod 3^(a−o) or is inconsistent. The output of a comparison is an affine order interval, intersected with that residue class, on **the same** j. The recovered seed is legal because clearing the denominator gives the unique dyadic guard of v. The exact final test is 0<y<x.

For each carry key (a,2^(−u)A mod 3^a), the shortest u and, among equal lengths, largest A suffice for **eventual** descent, since they give the smallest asymptotic slope and then smallest intercept. Compare that slope with the starting slope 2^t. Equality occurs only when u=t and a=o, and then the intercept decides. Larger-slope comparisons can only certify bounded slices; shorter competitors can require a positivity cutoff (keep it). This extends the previous compiler without claiming to find a proof for every integer.

Counting slope-surviving words using competitors of length at most t and **no more** odd steps than the root word:
```
 depth      9      12      16      18
 words     38     226    2114    7495
 same       7      44     394    1391
 union     11      82     751    2895
```
The union counts same-count tests or eventual strict slope improvement with fewer odds. This is a finite word census, not a density of unresolved integers or a bound on stopping time. Arbitrarily long all-odd words remain an explicit hostile family: z=3^t J−1 with J≥1, and, for each a<t, the shortest compatible word with a odds is all-odd, giving y=2^a3^(t−a)J−1>x=2^tJ−1. Longer words of that odd count cannot beat that slope. No positive integer realizes the infinite all-odd address.

## One-eighth wedge, then triangle versus pentagon

A faithful storage variant of the [signed multiplication-table overlap](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/research/collatz-two-sided-multiplication-table-graph-and-exact-seams.md) uses the wedge 0≤i≤j≤(M−1)/2 of an odd table of size M. In the unit row, cells (1,x) and (1,y) store the two numbers without reflection or reduction if M≥2max(x,y)+1. Carry the word and equality of arrival as separate edge marks. A **ternary sleeve** on the same wedge address retains the residue j mod 3^(a−o) when a>o. Thus a proposed tournament of order about twice the seed can read a genuine smaller-start receipt without replacing it by cyclic order. The wedge has capacity to store the mark; it does not generate the mark or supply the affine inequality.

For the geometry use two levels:

1. With clean data, one legal common-future edge from a smaller start suffices. In a dense, fully marked tournament, comparing affine transport around the triangles through any fixed root checks path independence: all edges then equal the ratios of the rooted transports, so every pentagon factors through the triangles. This is group multiplication of exact affine maps, not a count of oriented cycles. Validate legal words and the order witness separately.
2. With **one possibly false edge report** on a sparse overlap skeleton, recovering the rooted transport needs and is guaranteed by three edge-disjoint marked routes. Sufficiency: multiply along the three routes; at least two products are exact. Necessity for the transport-only model: a cut of size at most two can separate two different assignments of vertex gauges, agreeing away from the cut. Choose a reported vector within one error of each, so even reading all edges cannot distinguish them. A triangle and a pentagon alone both have a two-edge cut; increasing girth does not add a third check. K4 and the degree-three Petersen skeleton do have three edge-disjoint routes between each pair. For Petersen, a smaller shore of size at most four is a forest (girth five), and a five-site shore has at most five internal edges; the cubic degree gives cut at least three in every case. This is the useful degree-two/degree-three Moore analogy. It is an audit for the marks, not evidence for an actual Collatz edge or a proof of Collatz.

An alternative to a dense tournament is to keep just a **certificate DAG**: each covered seed or cylinder has one marked downward comparison and gives a pointer to its smaller seed's shared proof. A second alternative is a **two-clock address**, storing dyadic word legality and ternary inverse compatibility independently, but joining them at the same j before testing the signed height. The first saves repeated trajectory storage; the second allows mixed odd counts and modular refinement. Neither is interchangeable with an unweighted tournament of the same size.

A useful build target is a sparse cover of integer cylinders by smaller-start comparisons, optimized for **uncovered addresses**, not number of tournament vertices. The finite bank below separates cases the equal-count rule merges and shows precisely what a larger carrier still has to supply.

```js
function audit(D){
const p3=Array.from({length:D+1},(_,i)=>3**i),inv=(a,n)=>{let x=1,y=0,b=n;
 while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}return (x%n+n)%n;};
const iv=p3.map(p=>p===1?0:(p+1)/2), F=p3.map(()=>new Map());
F[0].set(0,[0,0,""]);
const S=[], start=[];
let L=[{o:0,C:0,r:0,w:"",ok:true,key:0}];
for(let t=1;t<=D;t++){
 const N=[],P=2**(t-1);
 for(const {o,C,r,w,ok,key} of L)for(let a=0;a<2;a++){
  const q=o+a,z=a?3*key+1:key,k=(z+(z%2)*p3[q])/2;
  const M=a?3*C+P:C, h=((p3[o]*r+C)/P)%2===a?r:r+P;
  N.push({o:q,C:M,r:h,w:w+a,ok:ok&&p3[q]>=2*P,key:k});
  const old=F[q].get(k);if(!old||old[0]===t&&old[1]<M)F[q].set(k,[t,M,w+a]);
 }
 const v=[0,0,0,0], ex=[];
 for(const {o,C,r,w,ok,key} of N)if(ok){
  v[0]++;
  const b=F[o].get(key);
  const same=b[0]<t||b[0]===t&&b[1]>C;
  if(same)v[1]++;
  const q0=(p3[o]*r+C)/(2*P);
  let hit=false;
  for(let j=0;j<o;j++){
   const f=F[j].get(q0%p3[j]);if(!f)continue;
   const [u,A,vw]=f;const p=2**u*p3[o-j],s=(2**u*q0-A)/p3[j],d=2*P-p;
   if(d>0){hit=true;if(!same&&ex.length<3)ex.push({t,o,w,r,vw,j,p,s,lower:Math.max(0,Math.floor((s-r)/d)+1,Math.floor(-s/p)+1)});break;}
  }
  if(hit)v[2]++;
  if(hit&&!same)v[3]++;
 }
 S.push({t,v,ex});L=N;
}
return S;}
const rows=audit(18);
if(JSON.stringify([9,12,16,18].map(t=>rows[t-1].v))!==
   "[[38,7,11,4],[226,44,82,38],[2114,394,751,357],[7495,1391,2895,1504]]")
 throw Error("receipt census");
```
