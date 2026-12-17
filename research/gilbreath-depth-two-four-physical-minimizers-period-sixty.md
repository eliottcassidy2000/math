# Depth-two/four minimum tapes have a genuine period-60 count

The [forced shared-zero and span theorem](https://github.com/eliottcassidy2000/math/blob/9b867db7c8881d1317ad2333a179b05414e611b4/research/gilbreath-depth-two-four-exact-span-and-shared-zero.md) gives the minimum combined half-span with period 12 in the precision s, for s≥12. Here a physical tape retains all intermediate sites, and translation does not multiply the count. Its number of minimizers has **least period 60**.

The baseline row, indexed by s mod 12, is
```
s mod 12 : 0 1  2 3 4 5 6 7 8 9 10 11
count    : 2 2 32 8 2 3 6 1 1 1 65  1
```
Apply exactly three overrides: at s≡2,15,22 mod 60 the counts are respectively **24,6,49**. In particular the class 10 mod 12 has three compressed minimizers: one touching pair, plus two length-12 bridges. Normally each bridge contributes 32 subdivisions; at s≡22 mod 60 each contributes 24. Modulo 11 accounts for the splitting of the 12-phase law: its doubling period 10 is the only one not dividing 12 among the primes that can change these counts. No actual-prime occurrence is asserted.

## Exact replay and closure

Take the affine compressed list O and the minimum offsets H verbatim from the linked span theorem's first code block. Each of its pairs [C,A] records the half-span excess C and all site coordinates of the form affine in q/4. The following replaces only the last loop. Prematurely collapsing a bridge would discard up to 62 distinct optimum tapes in one phase.

A collapsed tape must already be admissible by deletion, and its span is unchanged by inserting bridge sites. The first and last five-gap windows are identified by the two ends of the tape, so distinct legal subdivisions are not identified. A compressed tape of length 12 has its bridge between sites 5 and 6 in zero-based numbering; the other cases have no intermediate site to insert. Because the only candidates are at the known optimum, none has bridge half-length exceeding 12. Their residue data on the five odd primes through 13 repeat after 60. Under those five tests, at most five sites can be inserted, leaving at most 17 sites. The extra test at 17 eliminates none, as the 120-phase replay verifies. All primes ≥19 are automatic by cardinality; prime 2 is automatic in doubled coordinates. This proves the infinite period, not only a scan over sampled s.

```js
const P=[3,5,7,11,13], base=[2,2,32,8,2,3,6,1,1,1,65,1];
const exc={2:24,15:6,22:49}, counts=[];
for(let s=12;s<132;s++){
 const cells=[...P,17].map(p=>{
  let u=1;for(let j=0;j<(s-2)%(p-1);j++)u=2*u%p;
  return [p,u];
 });
 function passes(A,[p,u]){
  return A.length<p||new Set(A.map(([l,h])=>(l*u+h)%p)).size<p;
 }
 let seen=new Set();
 for(const [C,A] of O){
  if(C!==H[s%12]||!cells.slice(0,5).every(W=>passes(A,W)))continue;
  const d=A.length===12?A[6][1]-A[5][1]:1;
  if(d<1||d>12)throw Error("bridge "+s);
  if(A.length===12&&A[6][0]!==A[5][0])throw Error("nonconstant bridge");
  for(let k=0;k<1<<(d-1);k++){
   const T=A.slice();
   if(d>1){
    const [l,h]=A[5],I=[];
    for(let j=1;j<d;j++)if(k>>(j-1)&1)I.push([l,h+j]);
    T.splice(6,0,...I);
   }
   if(!cells.slice(0,5).every(W=>passes(T,W)))continue;
   if(T.length>17||!passes(T,cells[5]))throw Error("extra sieve "+s);
   const key=T.map(([l,h])=>l*2**10+h).join(",");
   if(seen.has(key))throw Error("duplicate tape "+s);
   seen.add(key);
  }
 }
 const expected=exc[s%60]??base[s%12];
 if(seen.size!==expected)throw Error("count "+s);
 counts.push(seen.size);
}
for(let d=1;d<60;d++)if(60%d===0&&counts.every((n,i)=>n===counts[(i+d)%120]))
 throw Error("smaller period "+d);
```

This extends the [earlier span-versus-subdivision dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/94bc65d4bfab5097e059eab947d82d70b793e57d/abstract-concepts/wheel-phase-clipping-and-bridge-facets.md): the count of physical objects can carry a sieve phase completely invisible to the scalar optimum.
