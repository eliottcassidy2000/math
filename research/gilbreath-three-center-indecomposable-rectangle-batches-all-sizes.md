# Exactly three centers support arbitrarily long indecomposable guard trades

**For every k≥3**, there is a full-wheel rainbow guard cycle on 6k sites with k vertex-disjoint rectangle switches at exactly three length midpoints. Switching all k preserves the palette and leaves one cycle. No proper nonempty subbatch preserves the palette. This extends the [three-rectangle example](https://github.com/eliottcassidy2000/math/blob/0c4545ead29a5ef0317ab9564125a9091f5d774e/research/gilbreath-rectangle-palette-three-centers-first-connected-mixing.md), which also proves mixed-center trades cannot use just two centers. The size refers to the constructed family; no physical-span optimum or consecutive-prime realization is claimed.

## Produce the two matchings on length labels

Use formal vertices L_x of label x and R_y of label T−y, with T large enough for the two sets of labels to be disjoint. A pair L_x R_y has sum T−(y−x); call y−x its color. An alternating cycle gives two matchings. Match each old pair to a new pair *of the same color* to obtain one rectangle specification. If both pairs had a label in common, equal sums would force the other label to agree too. Our two matchings share no pair.

* **k=2r+1, r≥1.** Put q=r+1. Run from L_0 to L_r by L_(i−1), R_i, L_i for i=1,…,r. Cross by R_(q+r) to L_(q+r−1), descend to L_q via R_i between L_i and L_(i−1), and close through R_q to L_0. This is a simple cycle: the two L runs are disjoint, and the R indices are 1…r and q…q+r. Each parity of its edges has r of color 0, r of color 1 and one of color q. Match the two parity sets by color in any order.
* **k=2q, q≥2.** On each of two disjoint index intervals use the cycle L_0,R_1,L_1,R_2,…,L_(q−1),R_q, translated for the second interval. One parity consists only of color 1; the other has one q and q−1 zeros. Reverse the parity designation on the second copy. This balances the global color counts. Every old/new pairing by color crosses from one copy to the other.

In either case, a proper putative neutral subbatch would select some of the matching pairs and preserve every involved label. On any alternating cycle of the two matchings it must select either every edge or none, because selection must agree at each label vertex. In the odd case there is just one cycle. In the even case the center-preserving switch pairs link the two cycles, so one cannot be taken without the other. This proves indecomposability, not merely failure to split into individual switches.

## Realize the pairs as an actual guard board

Work first in integer indices. If old lengths are (a,b) and new lengths are (c,d) with a+b=c+d, choose low coordinates t,t+c−b and high indices t+a,t+c. The old matched edges have indices a,b; swapping the highs gives c,d. Translate each rectangle separately to make its low coordinates distinct from all other lows and likewise for highs. All four local labels are distinct, so the two lows and the two highs within a rectangle are distinct.

For each rectangle, insert a fresh low filler between its highs and a fresh high filler from its second low to the first low of the next rectangle. The original cyclic segment is low₀, high₀, low filler, high₁, low₁, high filler, followed by the next segment. Each new filler can avoid finitely many integer values: its two edge labels vary with slope +1 or −1 and differ from each other by a nonzero constant. Choose it so these labels are distinct and avoid the used palette. The switch reverses only the internal high₀, low filler, high₁ segment. Thus all switches, even arbitrary partial batches, maintain one cycle; the obstruction to a proper subbatch is genuinely the palette, not connectivity.

Finally let B bound the absolute values of all site indices and length indices. By [Green–Tao](https://annals.math.princeton.edu/2008/167-2/p03), choose a prime progression of length 2M+1 with step d and center P, where M>4B+6k. Put the low sites at dL and the highs at P+dR, then translate the entire board so the least site is 0. All used labels are primes P+d*j. The span is at most P+2Bd, while the shortest label is at least P−Bd, strictly above half the span since P>4Bd. Each odd prime p≤6k divides d: otherwise the first p terms at or after P would include a multiple of p larger than p. The sites thus occupy at most two residue classes at each such p. Any larger prime misses a residue by cardinality. Geometric positions, label matchings and palette irreducibility are all preserved by this lift.

This is a boundary-gluing example in the sense of the [abstract-structures repair census](https://github.com/eliottcassidy2000/abstract-structures/blob/2dd79e9d076ae92a525454002bba77c5f3e74ff9/research/gilbreath-42-rainbow-guard-anchored-two-site-component.md): record which operation is held fixed. Here we change edges while holding sites and palette fixed; the alternating cycle in **length-label space** is a different object from the physical cycle.

## Integer replay

```js

function lengthCycles(k) {
 const L=x=>[0,x],R=x=>[1,x];
 if(k%2) {
  const r=(k-1)/2,q=r+1, w=[L(0)];
  for(let i=1;i<=r;i++)w.push(R(i),L(i));
  w.push(R(q+r),L(q+r-1));
  for(let i=q+r-1;i>q;i--)w.push(R(i),L(i-1));
  w.push(R(q)); return [[w,0]];
 }
 const q=k/2;return [0,4*k].map((s,h)=>[
  Array.from({length:q},(_,i)=>[L(s+i),R(s+i+1)]).flat(),h]);
}
function rectangles(k) {
 const bank=[new Map(),new Map()],T=20*k;
 for(const [w,flip] of lengthCycles(k))for(let i=0;i<w.length;i++){
  let [a,b]=[w[i],w[(i+1)%w.length]];if(a[0]) [a,b]=[b,a];
  const side=bank[(i%2)^flip], p=b[1]-a[1];
  if(!side.has(p))side.set(p,[]);
  side.get(p).push([a[1],T-b[1]]);
 }
 const out=[];
 for(const [p,old] of bank[0]){
  const nw=bank[1].get(p);
  if(old.length!==nw?.length)throw Error("color counts");
  old.forEach(([a,b],i)=>{const [c,d]=nw[i];out.push([a,b,c,d]);});
 }
 if(bank[0].size!==3||bank[1].size!==3||out.length!==k)throw Error("three centers");
 return out;
}
function geometry(Q) {
 const k=Q.length,L=[],R=[],V=[],labels=new Set(Q.flatMap(([a,b])=>[a,b]));
 if(labels.size!==2*k)throw Error("source rainbow");
 for(const [a,b,c,d] of Q){
  if(a+b!==c+d||new Set([a,b,c,d]).size!==4)throw Error("rectangle specification");
  let t=0;while(L.includes(t)||L.includes(t+c-b)||R.includes(t+a)||R.includes(t+c))t++;
  L.push(t,t+c-b);R.push(t+a,t+c);
 }
 const choose=(A,fn)=>{let z=0;while(A.includes(z)||fn(z).some(e=>labels.has(e)))z++;
  A.push(z);for(const e of fn(z))labels.add(e);};
 for(let i=0;i<k;i++){
  choose(L,z=>[R[2*i]-z,R[2*i+1]-z]);
  choose(R,z=>[z-L[2*i+1],z-L[(2*i+2)%(2*k)]]);
  V.push([0,2*i],[1,2*i],[0,2*k+i],[1,2*i+1],[0,2*i+1],[1,2*k+i]);
 }
 const old=V.map(([s,x],i)=>{const y=V[(i+1)%V.length][1];return s?[y,x]:[x,y];});
 const nw=old.map(([x,y],i)=>[x,i%6===0||i%6===3?y^1:y]);
 const val=([x,y])=>R[y]-L[x], pal=A=>A.map(val).sort((a,b)=>a-b).join(",");
 if(labels.size!==6*k||pal(old)!==pal(nw))throw Error("geometry palette");
 const touch=Array.from({length:6*k},()=>[]);
 for(const [x,y] of nw){touch[x].push(y+3*k);touch[y+3*k].push(x);}
 const reachable=(A,v)=>{const Q=[v],S=new Set(Q);for(const x of Q)for(const j of A[x])if(!S.has(j)){S.add(j);Q.push(j);}return Q.length;};
 if(touch.some(a=>a.length!==2)||reachable(touch,0)!==6*k)throw Error("connectivity");
 const owner=new Map;Q.forEach(([a,b],i)=>{owner.set(a,i);owner.set(b,i);});
 const dep=Q.map(([a,b,c,d])=>[owner.get(c),owner.get(d)]);
 if(dep.some((_,i)=>reachable(dep,i)!==k))throw Error("proper balanced subbatch");
 return {L,R,w:V};
}
for(let k=3;k<=100;k++)geometry(rectangles(k));
```
