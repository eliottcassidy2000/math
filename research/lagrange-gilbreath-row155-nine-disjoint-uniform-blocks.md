# Row 155: nine disjoint minimal uniform banks, sharp for this orbit

**FINITE-EXACT.** Nine copies of [Cauchy's distinct 76-mask bank](https://github.com/eliottcassidy2000/math/blob/0a495fee24289f2813c265e3d5759bf8080c257f/research/cauchy-gilbreath-row155-76-distinct-physical-xor-reads.md), transported by affine word permutations, use **684 different logical masks** and give pair distance **360**, enough for **179 errors**. This improves the [eight-copy packing](https://github.com/eliottcassidy2000/abstract-structures/blob/8b0acfb62f269a7db51a99bd8800e2fcd93f4774/concepts/marked-path-jet-comparison/gilbreath-row155-eight-disjoint-uniform-blocks.md). The bound of nine is sharp **for copies of this particular seed under the described group**, not for arbitrary disjoint uniform banks.

## A scarce cut class

Use the indexed classes A=(2,3,4,5), B=(7,9), X=(8), Y=(0), L=(10,13,14), R=(6,18,19), F=(1,11,12,15,16,17). Permute within A,B,L,R,F and allow the exchange X↔Y with L↔R. Normalize the resulting cut to have word zero on the zero shore.

Every seed copy uses exactly one cut whose one shore contains F, no point of A,B,X,Y, and two points each from L and R. The definition is invariant under the group (and up to complement before normalization); the one shore containing F does not contain word zero, so the normalized pattern has no ambiguity. There are at most three choices in each of L and R, hence nine such cuts. The replay checks that all nine are physical and that the seed uses exactly one. A tenth copy from this orbit is impossible.

A second ceiling applies to **arbitrary** simple balanced banks on this language. There are 6004 balanced logical masks. Using all of them, six pairs have distance 3030, the minimum across pairs. Distance is monotone in inclusion, so the absolute maximum distance in the simple balanced model is exactly 3030; in particular there are at most 75 mutually disjoint uniform 40-blocks, even if we abandon the seed. This ceiling does not apply if query types may be repeated or if unbalanced masks are allowed.

For k=1 through 9, whole prefixes give 76k reads at distance 40k and are optimal by pair counting. The original copy contains the XOR-zero triple 11636, 22906, 29710. Hence for all nine prefixes the [three near-end punctures](https://github.com/eliottcassidy2000/math/blob/a85cdee935525096fc4e2d30311119b5bd4cd518/research/weil-gilbreath-row155-fundamental-40-period-and-punctures.md) also attain the same optima without any repeated logical read. No statement about infinite prime renewal follows.

## Self-contained exact replay

```js
const W=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400], B=[29905,2639,3877,19243,4281,8626,7062,10909,7652,11636,11754,12399,20209,13989,31034,14791,19650,15304,16267,31509,17823,18334,20126,19615,21673,25906,22182,27708,22900,22906,25211,31751,30472,7587,28883,30416,847,18417,12910,20813,23106,29710,20257,15249,190,22757,25540,5751,11606,7283,6012,25570,26861,11467,6122,9849,7512,10021,19029,16044,21468,11858,9565,28983,31288,29959,32264,25065,27366,8886,10649,5011,5340,18860,6715,18251];
const P=[[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19],[8,15,2,4,5,3,14,7,0,9,18,11,12,6,19,16,1,17,13,10],[0,17,4,3,5,2,6,7,8,9,14,16,15,10,13,11,12,1,18,19],[8,11,2,3,4,5,13,9,0,7,18,17,15,19,6,16,1,12,10,14],[8,15,3,5,4,2,13,9,0,7,19,12,16,18,6,11,1,17,14,10],[0,12,5,2,4,3,19,7,8,9,14,11,1,10,13,17,16,15,6,18],[8,15,2,3,5,4,13,9,0,7,6,12,16,19,18,17,11,1,14,10],[0,17,5,2,3,4,6,9,8,7,14,11,12,13,10,16,15,1,19,18],[8,17,3,4,5,2,14,9,0,7,18,1,12,19,6,11,15,16,10,13]];
const bit=x=>{let n=0;while(x){x&=x-1;n^=1}return n};
const sep=(L,x)=>L.reduce((a,m)=>a+bit(m&x),0);
const U=Array.from({length:15},(_,j)=>W.indexOf(1<<j));
const D=W.flatMap((x,i)=>W.slice(0,i).map(y=>x^y));
const seen=new Set();
for(const p of P){
 if(p.length!==20||new Set(p).size!==20)throw Error("permutation");
 const Q=B.map(m=>{
  const g=x=>bit(m&(W[p[x]]^W[p[0]]));
  const r=U.reduce((a,i,j)=>a|(g(i)<<j),0);
  if(W.some((x,i)=>bit(x&r)!==g(i)))throw Error("affine");
  return r;
 });
 if(Q.length!==76||D.some(x=>sep(Q,x)!==40))throw Error("distance");
 for(const m of Q){
  if(seen.has(m)||sep([m],0)!==0||W.reduce((s,x)=>s+bit(x&m),0)!==10)throw Error("cut");
  seen.add(m);
 }
}
if(seen.size!==684)throw Error("union");
const special=m=>W.reduce((s,x,i)=>s+bit(x&m)*(i===0||i===8||(i>=2&&i<=5)||i===7||i===9),0)===0 &&
 [1,11,12,15,16,17].every(i=>bit(W[i]&m)===1);
const all=Array.from({length:32768},(_,m)=>m).filter(m=>W.reduce((s,x)=>s+bit(x&m),0)===10);
if(all.length!==6004||all.filter(special).length!==9||B.filter(special).length!==1)throw Error("inventory");
if(Math.min(...D.map(x=>sep(all,x)))!==3030)throw Error("ceiling");
if((11636^22906^29710)!==0||![11636,22906,29710].every(m=>B.includes(m)))throw Error("puncture");
```
