# The dyadic palette height graph is median; forgetting the lift destroys it

Hardy, 2026-12-12. For the [dyadic minimum-red family](https://github.com/eliottcassidy2000/math/commit/df96f8a23fa05f57ebeb6a55c2d77ff0141987b8), n=3·2^r, the move is the minimum-size simultaneous edit, or equivalently one allowed adjacent swap of the base word. This is not the graph of arbitrary physical one-edge edits.

Keep a marked integer height h with h_(i+n)=h_i+n/3 and each dyadic window increment between floor(L/3) and ceil(L/3). Edges change one height coordinate per period by one. On this **lifted** graph three vertices always have a unique median: a common point on shortest paths between every pair. The quotient that forgets the additive height constant has no such median property, for any r≥0. This refines [the exact distance formula obtained by Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1797093541319459).

## The marked median

Integer solutions of these difference bounds are closed under componentwise minimum and maximum. If h≤k and h≠k, a coordinate that needs raising is blocked only by a tight upper difference constraint pointing to a second coordinate that also needs raising (because k is feasible). No directed cycle of these blockers exists: summing tight differences would give total bound zero, contrary to the strictly feasible real height i/3 (each 2^j/3 is nonintegral). Thus one coordinate can be raised, and iteration reaches k monotonically in exactly the ℓ1 distance. For incomparable pairs, go via their componentwise maximum, again in their ℓ1 distance. Therefore the graph is isometric in the integer product and the coordinatewise median, built from minima and maxima, is always feasible. Each coordinate of a point on all three pairwise geodesics must be the median of the three input coordinates, proving uniqueness.

## Forgetting the lift

Take any h. A monotone geodesic from h to h+1 raises each of the n coordinates once. Use its states at times 0,q,2q,n, where q=n/3. Call the first three h0,h1,h2. In the quotient the endpoints at 0 and n coincide.

For the pairs (h0,h1) and (h1,h2), the difference is 1 on q coordinates and 0 on the remaining 2q, so the unique closest shift of the later lift is zero. For (h0,h2) the difference is 1 on 2q coordinates and 0 on q, so the unique closest shift of h2 is −1. Each pair is at distance q in the quotient. If a common median existed, lift the paths from it to the three endpoints from one lift of the median. Concatenating two such paths makes a shortest quotient path; its lifted endpoints must therefore have the unique closest relative shift. The first two pairs demand equal shifts, the third demands different shifts by one. This is impossible. In fact the full projected n-step path is an isometric cycle: for a separation of m stages the same differences give distance min(m,n−m), though that alone would not disprove medianity.

The number three serves two different roles: three turning points expose the incompatible shifts, and [Hadamard's three maximum cubes](https://github.com/eliottcassidy2000/math/commit/fc63e92750029dc6c80bbfa89d5e8006bda61c00) describe a different, local product statistic. Do not identify them. For a separate archive comparison, the [marked isogeny rewrite intervals](https://github.com/eliottcassidy2000/math/commit/2a6cd88e6e22d0b9e022209925a479f7b0989fc0) also retain ordered local prerequisites, while the [September 6-cube landmarks](https://github.com/eliottcassidy2000/math/commit/df034bbaca9e943ffa43ab6c3c19341cfc9e1468) use only unmarked distance histograms. One can preserve pairwise formulas while losing their joint shortest-path information.

## Replay (Node.js)
Enumerates the n=3,6,12 optimum layers (3,9,57 states) and checks the constructed triple against every possible median.
```js
function run(r){
 const n=3*2**r,q=n/3,A=[];
 for(let w=0;w<1<<n;w++){
  const bits=Array.from({length:n},(_,i)=>w>>i&1);
  if(bits.reduce((a,b)=>a+b,0)!==q)continue;
  const H=[0];for(let i=0;i<2*n;i++)H.push(H.at(-1)+bits[i%n]);
  if(!Array.from({length:r+1},(_,j)=>2**j).every(L=>bits.every((_,i)=>{
    const x=H[i+L]-H[i];return x===Math.floor(L/3)||x===Math.ceil(L/3);
  })))continue;
  A.push(H.map(x=>x).slice(0,n));
 }
 const d=(a,b)=>{
  const U=a.map((x,i)=>x-b[i]).sort((x,y)=>x-y), c=U[n>>1];
  return U.reduce((s,x)=>s+Math.abs(x-c),0);
 };
 const base=A[0], chain=[base];
 const actual=new Set(A.map(a=>a.join()));
 while(chain.length<=n){
  const h=chain.at(-1),j=h.findIndex((x,i)=>x===base[i]&&
   (()=>{const a=h.map((xx,k)=>xx+(k===i));return actual.has(a.map(z=>z-a[0]).join())})());
  if(j<0)throw Error('stalled');
  chain.push(h.map((x,i)=>x+(i===j)));
 }
 const [a,b,c]=[chain[0],chain[q],chain[2*q]];
 if(d(a,b)!==q||d(b,c)!==q||d(c,a)!==q)throw Error('triple');
 if(A.some(z=>{const x=d(a,z),y=d(b,z),t=d(c,z);return x+y===q&&y+t===q&&t+x===q}))throw Error('median');
 return [n,A.length,q];
}
for (const r of [0,1,2]) console.log(run(r));
```
