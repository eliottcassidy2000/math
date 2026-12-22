# Folded seven-cube: perfect syndrome partitions and the four-class trade barrier

**PROVED structural reduction; FINITE-EXACT census.** Inspired by [Riemann's four folded 64-lift fibers](https://github.com/eliottcassidy2000/math/blob/3c8e7460a64061bcda733d2fb33db31cc172493d/research/riemann-complete-rank11-metagraph-four-folded-64-cubes.md), this is about the actual seventh complement move, not an ordinary six-cube. Let V=F2^7/<1111111>. The seven moves are the coordinate classes. Number vertices by their unique representatives 0..63. Their metric is min(wt(x XOR y),7-wt(x XOR y)).

A local eight-symbol syndrome is a coloring in which every closed radius-one neighborhood contains all eight symbols. It allows a receiver knowing the previous vertex to identify no change or any of the seven possible changes in exactly three bits. Three bits are information-theoretically necessary; the receiver is not told a global move-independent linear decoder.

## 1. The structural reduction
Each color class is a perfect code: disjoint radius-one balls of size eight tile the 64 vertices. It has exactly eight centers at mutual distance at least three. Translate one center to zero. The other centers are represented by seven triples in the seven coordinates (take the unique weight-three representative of a distance-three class). Two such triples must intersect in exactly one point, since disjoint triples differ in six bits, and triples sharing two differ in two bits. The seven triples account for all 21 pairs once: a Fano plane. Conversely every Fano plane gives a perfect code. Its eight classes are a linear 3-space: for two intersecting lines, the complement of their symmetric difference is the third line through their intersection (the two remaining points form its other pair). Thus all perfect codes are cosets of one of the 30 labeled Fano planes: 7!/168=30, with eight cosets each, total 240. In particular every *individual* color class is affine, but an eight-color partition need not be a common affine quotient.

The full metric automorphism group is V semidirect S7. After fixing zero, the seven neighbors can be permuted arbitrarily. Every distance-two class is the unique other common neighbor of a named pair of these neighbors. A distance-three class is determined by the three distance-two subsets of its representative triple. Thus a permutation fixing all seven neighbors fixes everything.

## 2. Complete partitions
Unordered partitions into eight perfect codes number **27,360**. Their counts by number of distinct direction spaces are 1:30, 2:1,890, 3:10,080, 4:13,440, 8:1,920. Under translations and coordinate permutations there are exactly eleven orbits. The orbit size and direction multiplicity profile are:
- 30: (8)
- 840: (2,6)
- 630: (4,4)
- 5040: (2,2,4)
- 420: (4,4)
- 5040: (2,2,4)
- 2520: (2,2,2,2)
- 2520: (2,2,2,2)
- 6720: (2,2,2,2)
- 1680: (2,2,2,2)
- 1920: (1,1,1,1,1,1,1,1)
In particular only 30 are affine quotients, while 1,920 use eight different direction spaces. If the symbols are named, multiply the total by 8!.

## 3. A new meta-metagraph of decoders
A move replaces two classes by two new disjoint perfect codes with the same union, keeping six colors fixed (classes are unordered). Among disjoint pairs of codes, 11,760 different unions have a unique pair representation and 420 have exactly two. The complete decoder graph has one connected component of **25,440** vertices and **1,920 isolated vertices**, precisely the all-distinct-direction partitions. Degree frequencies (degree: count) are 0:1920, 4:13440, 8:10080, 12:1050, 16:840, 28:30. The all-distinct partitions are in one symmetry orbit, so analyze one:
- 0: 0,7,25,30,42,45,51,52
- 1: 11,12,17,22,32,39,58,61
- 2: 5,14,16,27,34,41,55,60
- 3: 1,10,23,28,36,47,50,57
- 4: 4,9,18,31,35,46,53,56
- 5: 2,15,21,24,33,44,54,59
- 6: 6,8,19,29,37,43,48,62
- 7: 3,13,20,26,38,40,49,63

No exchange of two OR three classes can move it (28 and 56 subsets). Four-class moves exist, exactly 14, each with one alternative replacement and four remaining classes. All lead to direction profile (2,2,2,2) in the large component. The 14 supports on the eight old labels are
0127, 0135, 0146, 0236, 0245, 0347, 0567, 1234, 1256, 1367, 1457, 2357, 2467, 3456.
Every triple of old labels occurs exactly once: S(3,4,8), the affine planes of the Boolean three-space up to relabeling. Thus the local one-error syndrome tolerates all seven physical moves, yet changing the decoder itself requires a four-class exchange, with exact affine-plane supports. This is a recursive symmetry distinction between marked tournament tilings and their readouts; not an assertion about all 4,979 vertices, actual consecutive primes or universal descent.

## 4. Three archive inputs and further direction
- [Gaussian 15/112/113 Lee diamond](https://github.com/eliottcassidy2000/math/blob/37efc0436f900e0cd65a18e0c191e5a46b4da527/05-knowledge/results/triple_15_112_113_20261201/LEE.md) provides the correct disjoint metric-ball argument; here the metric is the folded binary distance, not Lee.
- [Four-block projective trade for C19/C20](https://github.com/eliottcassidy2000/math/blob/37efc0436f900e0cd65a18e0c191e5a46b4da527/research/pooled-cycle-nineteen-twenty-projective-trade.md) suggests testing complete local replacements rather than deleting coordinates; here two- and three-class trades fail completely for the nonlinear orbit.
- [Eight-letter Fano bank completion](https://github.com/eliottcassidy2000/math/blob/37efc0436f900e0cd65a18e0c191e5a46b4da527/research/fano-bank-completion-without-enumeration.md) supplies the triple-intersection geometry; the new step is that all eight color classes may carry different Fano planes and that those classes themselves have an affine-plane trade geometry.
[Principia's current Collatz frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md) distinguishes actual lift/packet contraction from valid projected readouts. The example here is a concrete reason for checking whether local packet repairs communicate across charts before inferring a global contraction. No Collatz equivalence or proof is claimed.

## 5. Standalone exact replay (JavaScript)
```js
const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k};
const d=(x,y)=>Math.min(pop(x^y),7-pop(x^y));
const range=n=>Array.from({length:n},(_,i)=>i);
const key=a=>a.slice().sort((x,y)=>x-y).join(",");
const T=range(64).filter(x=>d(0,x)===3), dirs=[];
function bank(s,a){
 if(a.length===7){dirs.push([0,...a]);return}
 for(let i=s;i<T.length;i++) if(a.every(x=>d(x,T[i])>=3)) bank(i+1,[...a,T[i]]);
}
bank(0,[]);
let mp=new Map;
for(let a of dirs)for(let x of range(64)){
 let b=a.map(y=>x^y).sort((x,y)=>x-y);mp.set(key(b),{b,dir:key(a)});
}
const C=[...mp.values()], ix=new Map(C.map((c,i)=>[key(c.b),i]));
const M=C.map(c=>c.b.reduce((m,x)=>m|1n<<BigInt(x),0n)), full=(1n<<64n)-1n;
const by=range(64).map(x=>range(C.length).filter(i=>C[i].b.includes(x)));
const P=new Set;
function cover(mask,a){
 if(mask===full){P.add(key(a));return}
 let opts;
 for(let x=0;x<64;x++)if(!(mask>>BigInt(x)&1n)){
  let z=by[x].filter(i=>!(M[i]&mask));if(!opts||z.length<opts.length)opts=z;if(!opts.length)break;
 }
 for(let i of opts)cover(mask|M[i],[...a,i]);
}
cover(0n,[]);
const inc=(h,k)=>h[k]=(h[k]||0)+1, shape=a=>{let f={};for(let i of a)inc(f,C[i].dir);return Object.values(f).sort((a,b)=>a-b)};
const unpack=k=>k.split(",").map(Number);
const act=[];
for(let i=0;i<6;i++)act.push(x=>x^(1<<i));
for(let i=0;i<6;i++)act.push(x=>{let y=x^((((x>>i)^(x>>(i+1)))&1)*((1<<i)|(1<<(i+1))));return Math.min(y,y^127)});
const perms=act.map(f=>C.map(c=>ix.get(key(c.b.map(f)))));
const todo=new Set(P), orb=[];let allDistinct;
for(let k of todo){let Q=[k];todo.delete(k);for(let j=0;j<Q.length;j++)for(let p of perms){let l=key(unpack(Q[j]).map(i=>p[i]));if(todo.delete(l))Q.push(l)}
 let a=unpack(k),s=shape(a);orb.push([Q.length,s]);if(s.length===8)allDistinct=a;
}
const pairs=new Map;
for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++)if(!(M[i]&M[j])){
 let m=M[i]|M[j];if(!pairs.has(m))pairs.set(m,[]);pairs.get(m).push([i,j]);
}
const ph={},ch={},dh={};for(let v of pairs.values())inc(ph,v.length);
const todo2=new Set(P);
for(let k of todo2){let Q=[k];todo2.delete(k);for(let t=0;t<Q.length;t++){
 let a=unpack(Q[t]),deg=0;
 for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)for(let [u,v] of pairs.get(M[a[i]]|M[a[j]])){
  if(u===a[i]&&v===a[j])continue;deg++;let l=key([...a.filter((_,r)=>r!==i&&r!==j),u,v]);if(todo2.delete(l))Q.push(l);
 }inc(dh,deg);
}inc(ch,Q.length)}
const trades={};
for(let n=2;n<=4;n++){
 let blocks=[],dest={};
 function choose(i,a){
  if(a.length===n){
   let ids=a.map(j=>allDistinct[j]),mask=ids.reduce((s,x)=>s|M[x],0n);
   let opts=range(C.length).filter(j=>(M[j]&mask)===M[j]&&!ids.includes(j));
   function alt(left,sel){
    if(!left){blocks.push(a);inc(dest,shape([...allDistinct.filter((_,j)=>!a.includes(j)),...sel]).join(","));return}
    let x=0;while(!(left>>BigInt(x)&1n))x++;
    for(let j of opts)if((M[j]>>BigInt(x)&1n)&&(M[j]&left)===M[j])alt(left^M[j],[...sel,j]);
   }alt(mask,[]);return
  }
  for(let j=i;j<8;j++)choose(j+1,[...a,j]);
 }choose(0,[]);trades[n]={blocks,dest};
}
let triples={};for(let a of trades[4].blocks)for(let i=0;i<4;i++)inc(triples,key(a.filter((_,j)=>i!==j)));
if(Object.keys(triples).length!==56||Object.values(triples).some(x=>x!==1))throw Error("not Steiner");
console.log({directions:dirs.length,codes:C.length,partitions:P.size,orb,ph,ch,dh,trades});
```
