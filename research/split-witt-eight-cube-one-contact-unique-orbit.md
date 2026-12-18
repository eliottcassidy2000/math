# One isometry class at the 21-center, 19-mark eight-cube frontier

Use Gauss's [completed frontier](https://github.com/eliottcassidy2000/math/blob/27034ee395303d7d3ea35781eb4c991c6c31f061/research/split-witt-eight-cube-complete-frontier-and-one-sided-extension.md), and turn its one-contact case around: delete either of the contact's two endpoints first. The 21 centers then become a binary (8,20,3) code, and the classical classification supplies a very small set of possible parents.

**Exact classification:** all 21-center packings with 19 marked centers are isometric. Their two contact endpoints are not interchangeable by a symmetry. The stabilizer has order two and the nonidentity element permutes the coordinates as three transpositions and two fixed coordinates. Consequently there are 5,160,960 distinct labelled 21-sets in the fixed cube at this point of the frontier, with the marked set determined. Each has parity-shore sizes 12 and 9.

## Exhaustion by the deletion parents

Gauss's frontier excludes 21 isolated centers, so at least 19 marks on a 21-set means exactly one contact. Distances two are forbidden, independently of marks. All other distinct distances are at least three. Deleting either endpoint of the contact thus gives one of the five [classical code orbits catalogued by Östergård, Baicheva and Kolev](https://users.aalto.fi/~pat/72.html). Use their public [representative data](https://users.aalto.fi/~pat/opt/20.txt) in published order.

Scan every possible added word, rejecting an existing word or any word at distance two from a parent. The additions that remain in the five rows number (0,0,0,1,8). The fourth parent has just one addition. The fifth parent's eight additions are exactly the eight neighbors of one center; they are mutually at distance two, so only one can be kept. All nine extensions have one contact.

To compare extensions it is enough to try sending the two contact endpoints to 0 and 1 in each order. Translation sends the first endpoint to 0, the contact coordinate then goes to the low bit, and the other seven axes can be permuted arbitrarily. The replay gives the same minimum code for all nine witnesses. In a normalized witness the stabilizer replay fixes both contact endpoints and finds only the identity and (1 5)(2 6)(3 4) on the other coordinates, numbered 1 through 7. The fixed cube isometry group has order 2^8·8!, giving the labelled count. The unequal deletion types give another reason the endpoints cannot swap. They also imply that the automorphism group of parent 5 acts transitively on its eight extensions, so its order is 16; the single-extension parent 4 has stabilizer of order two.

This is a classification of the swollen 21-set, not a new classification of the five standard distance-three codes, and not a global shtuka statement. In Euler's [doubling lift](https://github.com/eliottcassidy2000/absolute-shtuka/blob/dbc08a89b02e490ef7b2eed493cdb45c474de29d/sources/split-witt-doubling-lift-preserves-named-contact-matching.md), the unique base contact is retained as named data; the calculation does not imply uniqueness of any lifted optimum.

## Archive transfers

- [March tournament Ω packing classification](https://github.com/eliottcassidy2000/math/commit/25965fe8d4e374befb84ea01ae69fc9adf5481d1): a packing census and a labelled contact census are not interchangeable.
- [July invariant–orbit dictionary](https://github.com/eliottcassidy2000/math/commit/0547dcce6f981ebb15b8449e688113387fca7246): distinguish the transport group, the retained marker, and the scalar statistic.
- [November weak-cut automorphisms through pointed cells](https://github.com/eliottcassidy2000/math/commit/6449a1848c47e4ea858218eb24af34cb6b6ae277): use the unique contact to fix the frame before counting stabilizers.

## Replay

Run as an ES module in Node with network access to the authors' data. Each entry prints the even-parent size and the added-word, mate, canonical-key triples. No private data are required.

```js

const f=await fetch("https://users.aalto.fi/~pat/opt/20.txt");
if(!f.ok)throw Error(f.status);
const a=(await f.text()).trim().split(/\s+/).map(Number),Q=[];
if(a[0]!==5||a[1]!==8||a.length!==107)throw Error("catalog header");
for(let i=2;i<a.length;i+=21){if(a[i]!==20)throw Error("catalog row");Q.push(a.slice(i+1,i+21));}
const pop=x=>{let z=0;for(;x;x&=x-1)z++;return z};
const P=[];function perms(a,b){if(!b.length){P.push(a);return}for(const x of b)perms([...a,x],b.filter(y=>y!==x))}
perms([],[1,2,3,4,5,6,7]); const fmt=A=>A.slice().sort((a,b)=>a-b).map(x=>x.toString(16).padStart(2,"0")).join("");
function key(C,s,t){
 let min=null;
 for(const u of [s,t]){
  const first=Math.log2(s^t), order=[first,...Array.from({length:8},(_,i)=>i).filter(i=>i!==first)];
  const N=C.map(x=>order.reduce((y,h,i)=>y|(((x^u)>>h&1)<<i),0));
  for(const p of P){
   const k=fmt(N.map(x=>p.reduce((y,h,i)=>y|((x>>(i+1)&1)<<h),x&1)));
   if(min===null||k<min)min=k;
  }
 }return min;
}
const out=[];
for(const C of Q){
 if(C.length!==20||C.some((x,i)=>C.slice(i+1).some(y=>pop(x^y)<3)))throw Error("source");
 const ext=[];
 for(let z=0;z<256;z++){
  if(C.some(y=>[0,2].includes(pop(z^y))))continue;
  const mates=C.filter(y=>pop(z^y)===1);if(mates.length!==1)throw Error("not a contact");
  ext.push([z,mates[0],key([...C,z],z,mates[0])]);
 }
 out.push([C.filter(x=>!(pop(x)&1)).length,ext]);
}
const ext=out.flatMap(pair=>pair[1]);
if(String(out.map(pair=>pair[1].length))!=="0,0,0,1,8")throw Error("extension census");
if(new Set(ext.map(x=>x[2])).size!==1)throw Error("more than one orbit");
console.log(out);
const A=[...Q[4],52],s=180,t=52;
const first=Math.log2(s^t),order=[first,...Array.from({length:8},(_,i)=>i).filter(i=>i!==first)];
const N=A.map(x=>order.reduce((y,h,i)=>y|(((x^s)>>h&1)<<i),0)),start=fmt(N),aut=[];
for(const u of [0,1])for(const p of P){
 const W=N.map(x=>p.reduce((y,h,i)=>y|((x>>(i+1)&1)<<h),x&1)^u);
 if(fmt(W)===start)aut.push([u,p]);
}
if(aut.length!==2||aut.some(x=>x[0]))throw Error("stabilizer");
console.log(aut,256*40320/aut.length);

```
