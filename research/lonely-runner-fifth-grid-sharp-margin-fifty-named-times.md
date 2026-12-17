# The sharp fifth-grid margin costs fifty named times

Combine the [sharp margin calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/83ed4d05cc41df744736be3ed40f0631e4dde880/research/lonely-runner-nine-mover-five-grid-sharp-margin-41-over-512.md) with the [minimum named banks](https://github.com/eliottcassidy2000/math/blob/ec84e82d7d1259bf6e69d25d0e522a63802211f3/research/lonely-runner-fifth-grid-normalized-probe-banks-five-and-seven.md). Keep the same six normalized seeds of the nine-mover family that survive the first four grids. Minimizing the number of fixed sign pairs at denominator 512 that always furnish separation **41/512** gives exactly **50**, not five. Every one of the 24 minimal five-time threshold banks guarantees exactly **33/512** in the worst case. So does every one of the four minimal seven-time banks after one time is unavailable.

## Certificates and what normalization costs

Across 196608 speed lifts there are 163274 distinct masks at margin 41. Exactly 36 numerators occur as the sole witness for some lift, so every bank must contain all 36. There are 5046 distinct masks disjoint from that forced set. Removing redundant supersets leaves 202 constraints of sizes 2 through 8. A greedy disjoint subfamily gives a lower bound of eleven additional probes. Exact branching on the smallest uncovered constraint excludes 13 further probes and exhibits a 14-element completion:
  
    41 45 51 57 77 83 87 111 125 169 173 199 211 215

Together with the forced set in the replay, these are the 50 named numerator pairs. At margin 41, allowing even one erasure is impossible regardless of bank size: a tuple can have just one witness pair. At maximum supported margin without an erasure, omitting normalization costs even more: any fixed bank independent of the speed tuple must use all **128** odd sign pairs. Indeed the family is preserved by common odd speed dilation; the sharp tuple with unique witness pair ±11 can be dilated to put that unique witness at any chosen odd sign pair modulo 512. This does not preclude cheaper unnormalized banks at a smaller separation margin.

## Exact replay

```js
const base=[1,11,15,27,28,29,44,46,51,52,55,57];
const circ=(x,m)=>{let r=x%m;return Math.min(r,m-r)};
const A=Array.from({length:128},(_,i)=>2*i+1);
const D=Array.from({length:512},(_,v)=>Uint8Array.from(A,a=>circ(v*a,512)));
const K=[59,69,187,197],H=[41,87,169,215],J=[...K,...H].map(a=>(a-1)/2);
const U=[],W=[];
for(let b=0;b<256;b++){
 const I=J.filter((_,i)=>b>>i&1);
 const h=J.slice(0,4).filter((_,i)=>b>>i&1).length;
 if(h===3&&I.length===5)U.push(I);
 if(h===4&&I.length===7)W.push(I);
}
const best=[U,W].map(x=>x.map(()=>512)), pool=new Set(), S=[];
for(let b=0;b<4096;b++){
 const v=base.map((x,i)=>x+128*(b>>i&1)), C=new Set();
 for(let a=1;a<128;a+=2)if(v.every(x=>circ(x*a,256)>=16))C.add(circ(a,32));
 if(C.size!==3)continue;
 const fix=[...C].map(x=>8*A.find(y=>x*y%32===1));
 S.push([...v,...fix].map(x=>circ(x,256)));
}
const cnt=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
for(const v of S)for(let b=0;b<32768;b++){
 const x=v.map((y,i)=>y+256*(b>>i&1));
 const s=A.map((_,j)=>Math.min(...x.map(y=>D[y][j])));
 let m=0n;for(let i=0;i<128;i++)if(s[i]>=41)m|=1n<<BigInt(i);
 if(!m)throw Error('margin guarantee');pool.add(m);
 for(const [i,B] of [U,W].entries())for(const [j,I] of B.entries())
  best[i][j]=Math.min(best[i][j],I.map(k=>s[k]).sort((a,b)=>b-a)[i]);
}
if(S.length!==6||U.length!==24||W.length!==4||
   best.flat().some(x=>x!==33)||pool.size!==163274)throw Error('census');
const forced=[...pool].filter(x=>cnt(x)===1).reduce((a,b)=>a|b,0n);
if(cnt(forced)!==36)throw Error('forced');
const leftover=[...pool].filter(x=>!(x&forced)).sort((a,b)=>cnt(a)-cnt(b)), E=[];
for(const x of leftover)if(!E.some(y=>(x&y)===y))E.push(x);
if(leftover.length!==5046||E.length!==202)throw Error('kernel');
function can(L,k){
 if(!L.length)return true;
 let used=0n,need=0;
 for(const x of L)if(!(x&used)){used|=x;if(++need>k)return false}
 let b=L[0];
 while(b){const x=b&-b;b^=x;if(can(L.filter(y=>!(y&x)),k-1))return true}
 return false;
}
const extra=[41,45,51,57,77,83,87,111,125,169,173,199,211,215]
 .reduce((b,x)=>b|(1n<<BigInt((x-1)/2)),0n);
if(can(E,13)||!E.every(x=>x&extra)||cnt(extra|forced)!==50)throw Error('optimum');
console.log(A.filter((_,i)=>(forced>>BigInt(i))&1n));
```

The cost is for fixed physical times on the stated conditional family. It is neither a lower bound on arbitrary adaptive probe cost nor a proof of the runner conjecture.

[Concurrent independent census](https://github.com/eliottcassidy2000/math/blob/821d18f7bbb3d652fdd737bf475704146c4bfd49/research/lonely-runner-fifth-grid-sharp-margin-fixed-bank-fifty.md) also obtains 50 and the unnormalized 128, and additionally classifies all 36 minimum 41-margin banks and the unique eight-time 40-margin bank. The minimum-cardinality threshold-32 bank margins above price a different point on this frontier.
