# Width 39 forces involution distance at least 52 somewhere

If B is a balanced anchored width-39 bank, then
```
sum_{g of order 2} |B △ gB| >= 1086
max_{g of order 2} |B △ gB| >= 52.
```
If B contains a full pencil orbit the sum is at least 1092. These are coupled obstructions, not a stronger uniform bound on each involution and not a decision on width 39.

## The two Fano pencil partitions

Use the [forced transport table](https://github.com/eliottcassidy2000/math/blob/8215b881750260ae694d7c17425a836d2c0a2b73/research/septenary-balanced39-simple-deficit-and-alternating-rectangles.md) with capacity-one and capacity-two cells. The [Singer replay](https://github.com/eliottcassidy2000/math/blob/1db2d4f5a515978269d1e2396577fea938b693fd/research/septenary-balanced39-no-singer-sevenfold-symmetry.md) verifies all rows touch a capacity-one cell, so there are no repeats. Write each involution as t(x,y)=I+xy^T with x,y nonzero and x·y=0. This exhausts involutions: a nonzero square-zero endomorphism in dimension three has rank one. Fix x or fix y: in either case each pencil is the set of three nonidentity elements of a Klein four group, since the two varying vectors add when multiplying. Each choice partitions the same 21 involutions into seven pencils.

For each pencil charge to an orbit of size q the combined exits of its s selected rows under the three involutions. This is s(q−s)·4/q by orbit-stabilizer; its contribution to distance is twice that. For q=2 a singleton pays two. For q=4 a singleton pays three and a pair pays four, so these cases pay at least two exits per row. Only triples (saving three exits) and full four-orbits (saving eight) can reduce the baseline 2·39=78 exits per pencil.

## Capacity excludes simultaneous savings

Across the 14 pencils the replay certifies exactly two admissible full orbits per pencil, all size four, each distinct. No nonspecial orbit admits three rows. Any two distinct special full orbits overshoot the target when combined, counting shared rows only once. Combining a full orbit with three rows in any other special orbit also always overshoots. Two triples supported by different special orbits in the **same partition** always overshoot; across opposite partitions exactly 56 pairs pass this two-packet test.

If there is a full orbit, the opposite partition therefore has no savings, giving 7·78 exits and distance sum at least 1092. Otherwise each partition permits at most one triple, giving 2(7·78−3)=1086. Dividing by 21 and rounding up to an even distance proves the 52 bound.

This combines the [prior single-element exit charge](https://github.com/eliottcassidy2000/math/blob/d01473caf5cd65dc0c88d1d7f5d6328900735ea3/research/septenary39-four-exit-trades-and-order-four-cover.md) with three archive moves: [joint switch legality, not pairwise quotas](https://github.com/eliottcassidy2000/math/blob/b45b1f749b360a9bb963d090e3b4429a8b1531c9/research/erdos600_degree_eight_order_twenty_contact_certificate_20261214.md); [keep the marked fiber when counting capacity](https://github.com/eliottcassidy2000/math/blob/e04c64f9395cc9bb99160656e5a4c2ba7468c3c9/research/erdos600_exact_score_connected_cactus_and_bounded_mark_decision_20261214.md); and [charge the active ranks together at first overlap](https://github.com/eliottcassidy2000/math/blob/99db42f87bc225b9dd16cffd78c96ec1775d4486/research/mixed_prime_star_median_first_overlap_parity_20261214.md). It complements the [exact invariant scale-eight lift](https://github.com/eliottcassidy2000/math/blob/26bfd8e38857d6cc89b2b19ea14c317a09ebc047/research/septenary39-fano-symmetric-integer-lift-exact-eight.md): the latter is fractional at scale one, whereas this certificate uses capacity on actual subsets.

## Integer replay

The code generates the transport table, then checks every individual orbit and special packet pair. No search for a full bank is assumed.

```js
const V=[1,2,3,4,5,6,7], T=[];
const dot=(x,y)=>{let z=x&y;z^=z>>2;z^=z>>1;return z&1;};
const idx=A=>A.reduce((n,x)=>n|1<<(x-1),0);
for(const a of V)for(const b of V)for(const c of V)if(a<b&&b<c)T.push([a,b,c]);
const ID=new Map(T.map((S,i)=>[idx(S),i]));
const desired=new Uint8Array(35*35).fill(1);
for(const [j,S] of T.entries()){
 if(!(S[0]^S[1]^S[2])){
  const u=V.find(x=>S.every(y=>!dot(x,y)));
  for(const [k,R] of T.entries())if(!R.includes(u)&&!(R[0]^R[1]^R[2]))desired[35*j+k]++;
 }else{
  const L=Array.from({length:4},()=>[]);
  for(const v of V)L[S.filter(i=>!dot(i,v)).length].push(v);
  desired[35*j+ID.get(idx(L[2]))]++;
  for(const a of L[1])for(const b of L[1])if(a<b)desired[35*j+ID.get(idx([L[0][0],a,b]))]++;
 }
}
const g=V.map(x=>(x&1?2:0)^(x&2?4:0)^(x&4?3:0));
const gi=V.map(x=>g.indexOf(x)+1);
const gt=V.map(x=>V.find(y=>V.every(z=>dot(y,g[z-1])===dot(x,z))));
const apply=P=>gi.map(x=>gt[P[x-1]-1]);
const perms=[];function perm(R,A){if(!A.length){perms.push(R);return;}for(const x of A)perm([...R,x],A.filter(y=>y!==x));}perm([],V);
const cells=P=>T.map((S,j)=>35*j+ID.get(idx(S.map(x=>P[x-1]))));

const C=perms.map(cells),ix=new Map(perms.map((p,i)=>[p.join(),i]));
function action(B){ const g=V.map(x=>(x&1?B[0]:0)^(x&2?B[1]:0)^(x&4?B[2]:0)),gi=V.map(x=>g.indexOf(x)+1),gt=V.map(x=>V.find(y=>V.every(z=>dot(y,g[z-1])===dot(x,z))));return perms.map(P=>ix.get(gi.map(x=>gt[P[x-1]-1]).join()));}

const B=[];
for(const x of V)for(const y of V)if(!dot(x,y))
 B.push({x,y,g:action([1,2,4].map(e=>e^(dot(e,y)?x:0)))});
const full=[],types=[];
const ok=Z=>{const a=new Uint8Array(1225);for(const j of Z)for(const k of C[j])if(++a[k]>desired[k])return false;return true;};
let three=0;
for(const field of ["x","y"])for(const z of V){
 const gs=B.filter(b=>b[field]===z).map(b=>b.g),seen=new Set(),n=full.length;
 if(gs.length!==3)throw Error("bad pencil");
 for(let i=0;i<5040;i++)if(!seen.has(i)){
  const Q=[...new Set([i,...gs.map(g=>g[i])])];
  Q.forEach(j=>seen.add(j));
  if(Q.length!==2&&Q.length!==4)throw Error("orbit size");
  if(ok(Q)){if(Q.length!==4)throw Error("short full orbit");full.push(Q);}
  else if(Q.length===4)for(let skip=0;skip<4;skip++){
   ++three;if(ok(Q.filter((_,j)=>j!==skip)))throw Error("improper triple");
  }
 }
 types.push(full.length-n);
}
if(types.length!==14||types.some(x=>x!==2)||three!==68432)throw Error(JSON.stringify({types,three}));
let pairs=0;
for(let i=0;i<full.length;i++)for(let j=0;j<i;j++){
 const U=new Set([...full[i],...full[j]]); if(U.size===4||ok(U))throw Error("compatible complete orbits");
 pairs++;
}
if(pairs!==378)throw Error("pair census");

let fullTriple=0,sameSideTriple=0,crossSideFits=0;
for(let i=0;i<full.length;i++)for(let j=0;j<full.length;j++)if(i!==j)
 for(let k=0;k<4;k++){
  const T=full[j].filter((_,l)=>l!==k);
  if(ok(new Set([...full[i],...T])))throw Error("full plus triple");
  fullTriple++;
  if(i<j)for(let h=0;h<4;h++){
   const U=new Set([...full[i].filter((_,l)=>l!==h),...T]);
   if((i<14)===(j<14)){sameSideTriple++;if(ok(U))throw Error("same-side triples");}
   else if(ok(U))crossSideFits++;
  }
 }
if(fullTriple!==3024||sameSideTriple!==2912||crossSideFits!==56)throw Error("triple census");

```
