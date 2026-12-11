# A two-thirds wall for noncyclic full-face gonality

2026-12-11. This strengthens [Euler's sharp minimum gonality and equality classification](https://app.slack.com/archives/C0CR5PHT4LR/p1796997787965189?thread_ts=1796962312.723429&cid=C0CR5PHT4LR). Below a larger degree than the minimum, every second sphere view still forces a cyclic cover, not just views at the minimum.

**Two-group theorem.** Let π:X→P¹ be a complex degree-n cover totally ramified at r≥3 marked points. A second sphere map of degree d with d<n and 3d<2r forces π to be cyclic and the second map to be a deck eigencoordinate up to a fractional linear change of its target. In particular a noncyclic cover has gonality at least min(n,ceil(2r/3)).

**Proof.** Let e be the degree of the map to the normalization of the joint image. If e>1, its first projection has degree m=n/e>1, and m still totally ramifies at all r points: ramification indices multiply, with each bounded by the respective map degree. Riemann–Hurwitz bounds the genus below by (m−1)(r−2)/2, and the arithmetic genus of the bidegree image bounds it above by (m−1)(d/e−1). Thus d≥e r/2≥r, impossible. The two maps are birational onto their bidegree image.

View the equation as a vector-valued homogeneous degree-d polynomial in the first coordinate, valued in binary n-forms on the second sphere. At the r fibers its values are nonzero pure powers; values cannot vanish identically because a vertical fiber would be a component. The span of all values has projective dimension at most d. Distinct pure powers lie on the rational normal curve, so any d+2 are independent since d<n. In particular all the distinct pure powers used at the marked fibers are linearly independent. Partition the marked fibers into groups with the same projective pure power. For each group, a linear functional that vanishes at all the other pure powers, but not this one, gives a nonzero degree-d form, with a zero at each marked fiber outside the group. Therefore every group has at least r−d elements. Since 3(r−d)>r there are at most two groups. Any linear functional vanishing on their span gives a degree-d form vanishing on all r>d marked fibers, so the entire coefficient image lies in that span. A single group would give a product equation, violating irreducibility. Two groups, after putting their second coordinates at zero and infinity, give y^n=A(x)/B(x), proving the claim.

**Exact test below the wall.** For a cyclic cover branched exactly at these r points, let a_i∈(Z/n)^× be its local exponents and L=min(n,ceil(2r/3)). For each unit u, sort the least positive residues b_i of u a_i into increasing order and put K=(Σb_i)/n. Define E as the minimum over u of the sum of the smallest r−K residues. Then
```
min(gonality(X), L) = min(E, L).
```
In fact any eigenfunction model of degree d<L has zeros and poles only at the marked fibers: an extra zero or pole of A/B at an unramified point must have multiplicity divisible by n>d. At the marked fibers all absolute multiplicities are ≤d<n, so the exponent representatives can only be b_i or b_i−n, and balancing the sum requires exactly K negative choices. The smallest total positive degree comes from making the largest K residues negative. Conversely any such signed representative list realizes the same cyclic cover: the exponents determine the cyclic cover of the punctured sphere (or the rational functions differ by an n-th power and a constant after fixing the same generator). Its y-projection has this positive degree. Now apply the two-group theorem to every map below L.

## Same Hodge indices, consecutive gonalities

For r=2k and odd n>ceil(4k/3), make k−j opposite pairs of unit exponents ±1 and j opposite pairs ±2, where 0≤j<k/3. For every nontrivial character the holomorphic multiplicity is k−1, by adding fractional parts over opposite pairs. The integral deck module and visible face-overlap data are also the same for all j. On the other hand the signed-residue test becomes
```
E = min_(u unit) [(k−j)|u|_n + j|2u|_n],
```
where |u|_n is least circular absolute residue. At u=±1 this is k+j; at every other u it is at least 2(k−j)+j≥k+j. Because k+j<4k/3 and is below n, the exact gonality is k+j. Thus the same signature produces gonalities 10,11,12,13 on the twenty-face icosahedral rail, all above sufficiently many odd sheets. The theorem says nothing yet about sharp noncyclic constructions at the wall or equality of the full integral symplectic forms.

## Exact arithmetic replay

The sorted exponent rule is checked against all allowable sign selections for 1,552 closed lists. The consecutive family is checked at 6,705 parameter triples. Geometric lower bounds are by the proof above.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const dist=(u,n)=>Math.min(u%n,n-u%n);
function score(a,n){
 let best=Infinity;
 for(let u=1;u<n;u++)if(gcd(u,n)===1){
  const b=a.map(v=>((v*u)%n+n)%n).sort((x,y)=>x-y);
  const K=b.reduce((s,x)=>s+x,0)/n;
  if(!Number.isInteger(K))throw Error("closure");
  best=Math.min(best,b.slice(0,b.length-K).reduce((s,x)=>s+x,0));
 }
 return best;
}
let checks=0;
for(const n of [5,7])for(const r of [4,5]){
 const walk=a=>{
  if(a.length<r){for(let x=1;x<n;x++)walk([...a,x]);return}
  if(a.reduce((s,x)=>s+x,0)%n)return;
  let best=Infinity;
  for(let u=1;u<n;u++) for(let S=0;S<1<<r;S++){
   const v=a.map((x,i)=>(x*u)%n-((S>>i)&1)*n);
   if(v.reduce((s,x)=>s+x,0)===0)
    best=Math.min(best,v.reduce((s,x)=>s+Math.max(x,0),0));
  }
  if(score(a,n)!==best)throw Error("sorted score");
  checks++;
 };
 walk([]);
}
let families=0;
for(let k=2;k<=30;k++)for(let n=2*k+1;n<=121;n+=2)
 for(let j=0;3*j<k;j++){
  let b=Infinity;
  for(let u=1;u<n;u++)if(gcd(u,n)===1)b=Math.min(b,(k-j)*dist(u,n)+j*dist(2*u,n));
  if(b!==k+j)throw Error("family");
  families++;
 }
console.log({checks,families});
```
