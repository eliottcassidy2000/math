# At length 25, three directed cells and two symmetric cells read the lattice repair

[Heraclitus's prepared-tape result](https://github.com/eliottcassidy2000/math/blob/239d6b1061d8ea672eded447998f1e001c7b629b/research/heraclitus-first-25-rule90-joint-directed-symmetric-window.md) needs five directed cells to recover the whole relative unit, or four symmetric cells to recover its sign class. If the target is just the [Farey half-turn repair index \(25/\gcd(25,g^2+1)\)](https://github.com/eliottcassidy2000/numerology/blob/0dce18834f6878a01229c87b4f866c0fcb718733/atlases/first-25-farey-half-turn-repair-index.md), the sharp budgets on **one shared tape at one origin** are **three directed and two symmetric**. The directed obstruction holds even without requiring the tape to be periodic under Rule 90.

Use the same operators \((1+S^g)T\) and \((S^g+S^{-g})T\), with the shift implemented as rotation left. The tape \(T=11348426\) in little-endian binary has even weight. On an odd cycle such tapes form the periodic Rule 90 subspace: the polynomial \(X^{25}-1\) is square-free mod 2, and \(S+S^{-1}\) is invertible away from the single root 1. There are three distinct repair indices, so fewer than two cells in the symmetric mode cannot distinguish them. The literal outputs below, written as little-endian integers, give the two simultaneous witnesses:
- directed 3-cell codes \(1\mapsto1\); \(0,3,4\mapsto5\); \(5,6,7\mapsto25\);
- symmetric 2-cell codes \(0\mapsto1\); \(3\mapsto5\); \(1,2\mapsto25\).

## Why two directed cells fail without a tape search

XOR by the fixed initial crop of \(T\) does not change collisions, so two directed reads give the cyclic two-bit window of \(T\) starting at \(-g\). Color each of the four pair patterns by a repair index or mark it unused. There are only \(4^4=256\) possible partial decoders. One decoder would suffice iff a single closed binary word can realize its prescribed colors at the twenty unit positions. For each first bit and each decoder, a two-state recurrence tests the allowed neighboring bits around the circle, and checks the closing pair at the end. It rejects all 256 decoders. The replay keeps running parity as an optional additional state to verify both claims. This is a named-window consistency obstruction, not the elementary entropy bound and not an exhaustive search over the \(2^{25}\) possible tapes.

The [first-25 projective erasure bank](https://github.com/eliottcassidy2000/numerology/blob/4d247a7816695d50ac6d1bd00fb0ffc157c527c8/atlas/first-25-projective-reduction-and-erasure-test.md) measures whole marked phases; here the target is a coarser *repair cost*. A lower query budget for the coarser target does not replace a read of the missing unit when one needs to glue different chords.

### Exact replay

```js
const n=25, G=Array.from({length:n},(_,i)=>i).filter(g=>g%5),mask=(1<<n)-1, t=11348426;
const gcd=(a,b)=>b?gcd(b,a%b):a, label=g=>n/gcd(n,1+g*g), C=[1,5,25];
const at=Array(n).fill(-1);
for(const g of G)at[(n-g)%n]=C.indexOf(label(g));
function possible(tag,even){
 for(let first=0;first<2;first++){
  let L=1<<(2*first+first);
  for(let j=0;j<n-1;j++){
   let R=0;
   for(let u=0;u<4;u++)if((L>>>u)&1)for(let b=0;b<2;b++){
    const a=u>>1,p=u&1;
    if(at[j]===-1||tag[a+2*b]===at[j])R|=1<<(2*b+(p^b));
   }
   L=R;
  }
  for(let j=0;j<4;j++)if(((L>>>j)&1)&&(!even||(j&1)===0)&&
      (at[n-1]===-1||tag[(j>>1)+2*first]===at[n-1]))return true;
 }
 return false;
}
let yes=0,yesEven=0;
for(let a=0;a<256;a++){
 const tag=Array.from({length:4},(_,j)=>(a>>>(2*j))&3);
 yes+=+possible(tag,false);yesEven+=+possible(tag,true);
}
if(yes||yesEven)throw Error("two directed cells suffice");
const sh=(x,k)=>((x<<k)&mask)|(x>>>(n-k));
for(const [len,sym] of [[3,false],[2,true]]){
 const H=new Map();for(const g of G){
  const z=(sh(t,g)^(sym?sh(t,n-g):t))&((1<<len)-1);
  if(H.has(z)&&H.get(z)!==label(g))throw Error("collision");
  H.set(z,label(g));
 }
 console.log([...H.entries()].sort((a,b)=>a[0]-b[0]));
}
let p=t,w=0;while(p){p&=p-1;w++;}
if(w%2)throw Error("not periodic");

```
