# A short transfer polynomial for the named Petersen triangle repair

The [endpoint-slots atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/e5a83b8b7f5b8a81209ff7afbffedb2ccf0b3758/abstract-concepts/paid-graft-parallel-bundle-endpoint-slots.md) suggests keeping occupied endpoint slots rather than just panel counts. Nemenyi’s [census](https://github.com/eliottcassidy2000/math/blob/a8aa4e06d968a0afb8444e7bb8de56e2d473de4e/research/erdos600_petersen_three_deletion_orbit_census_20261213.md) identifies the Petersen fifteen with KG(6,2); Littlewood’s [maximum-trade proof](https://github.com/eliottcassidy2000/math/commit/76015230bacc2ef6211b58c49b33a5ca8b2f2c7d) explains the six-insertion term. Here is an analytic count of **all** insertions after a named triangle is deleted, including the non-improving terms.

Write A,B,C for its three disjoint two-letter pairs. Remove all three edges on A,B,C. Every original nonedge has three old common neighbors. It can now be inserted only if one was removed from its common-neighbor set, so one endpoint must be a deleted-triangle vertex, say A, and the other a mixed pair containing a letter of A and one letter of a distinct destination B or C. All 24 such candidates have exactly two surviving common neighbors, both mixed pairs. An insertion is already saturated, so no subsequent triangle may use two inserted edges. Every surviving old edge had its original unique triangle retained, so it can gain at most one page.

**Source rule.** For a candidate from A to a mixed pair of type AB, the two witnesses use the other B letter and both C letters. Thus two candidates of different destination from A share one old A-spoke and are incompatible. For two candidates of the same destination their B letters must differ, or both old spokes would be reused. Their A letters must agree: if they differ, the two targets are disjoint, creating a triangle with two inserted edges. Conversely agreeing A letters and opposite B letters use disjoint old spokes and make the new targets nonadjacent. There can be at most two candidates out of A. For a fixed destination the single/double weight is P=4z+2z².

**Interaction rule.** For distinct sources, they conflict exactly when they use the same destination and a pair of their targets uses *different* letters there. In that case the undirected old edge between the targets is used once by each new triangle; when the target letters agree, that old edge does not exist. To see exhaustiveness, the old spokes have different source ends and cannot be shared; any shared old edge between mixed pairs must join the targets of the two insertions, so they must have the same destination type in common. Two new edges with different sources can share only a target, and then their other ends are in the deleted triangle, hence nonadjacent. The restrictions account for all overloads. A collision of destinations therefore allows just one candidate from each source with the *same* destination letter, giving weight 8z².

Count by the number of active sources:
- none: 1;
- one: 6P;
- two: 3 choices of inactive source, then 3 distinct-destination maps and 1 collision, giving 9P²+24z²;
- three: 2 cyclic destination maps and 6 maps with one collision, giving 2P³+48z²P.

Therefore the exact polynomial is
```
1+6P+9P²+24z²+2P³+48z²P
= 1+24z+180z²+464z³+324z⁴+96z⁵+16z⁶.
```
The 16 top terms use a directed 3-cycle and one fixed letter per source. This derives the 324, 96 and 16 improving counts independently without search. It does not claim all three-deletion configurations are analytically classified (the linked census does that), nor does it prove either limit in Erdős #600.

## Direct replay
```js

const V=[];for(let a=0;a<6;a++)for(let b=a+1;b<6;b++)V.push((1<<a)|(1<<b));
const A=Array(15).fill(0), E=[], T=[3,12,48];
for(let i=0;i<15;i++)for(let j=i+1;j<15;j++)if(!(V[i]&V[j])&&!(T.includes(V[i])&&T.includes(V[j]))){A[i]|=1<<j;A[j]|=1<<i;E.push([i,j]);}
function pop(x){let s=0;for(;x;x&=x-1)s++;return s;}
const F=[];for(let i=0;i<15;i++)for(let j=i+1;j<15;j++)if((V[i]&V[j])&&pop(A[i]&A[j])<=2)F.push([i,j]);
const counts=[];
const added=[];
function check(){
 for(const [u,v] of [...E,...added])if(pop(A[u]&A[v])>2)return false;
 return true;
}
function f(start){
 counts[added.length]=(counts[added.length]||0)+1;
 for(let j=start;j<F.length;j++){
   const e=F[j],[u,v]=e;A[u]^=1<<v;A[v]^=1<<u;added.push(e);
   if(check())f(j+1);
   added.pop();A[u]^=1<<v;A[v]^=1<<u;
 }
}
f(0);
if(F.length!==24||counts.join()!=="1,24,180,464,324,96,16")throw Error("fixed triangle census");

```
