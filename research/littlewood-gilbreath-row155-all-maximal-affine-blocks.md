# All 3,105 maximal balanced affine blocks on row 155

On the [20-word row-155 language](https://github.com/eliottcassidy2000/math/blob/093e4a558ae30041fb5c7ab8b9cc1a9090c1ae0b/research/gilbreath-row155-uniform-period-40-exact-76-physical-reads.md), there are exactly **3,105 balanced flats of maximum dimension eight**. Their dimension-seven halves give **663,795 unordered parallel Gram-preserving trades**. Neither count implies a uniform distance-2240 bank.

## Three candidate signatures, two live cases

Use [the pairing proof of the maximum rank](https://github.com/eliottcassidy2000/math/blob/ae6df06f8c874a8d0e73470a37c257310baad1bf/research/lagrange-gilbreath-row155-largest-balanced-affine-block.md): pair plus and minus words in each projection fiber. At maximum rank the ten paired differences span a seven-space; the relations among them are a hyperplane of the four-dimensional word-relation space. Tag each word by the four circuits containing it. Endpoints of every pair have either the same signature or a difference equal to the nonzero normal w to the relation hyperplane. All classes {s,s XOR w} must have even size. This leaves only w=2,12,14 in the displayed basis.

Conversely any perfect matching within those classes supplies a rank-seven set of differences (the hyperplane gives rank at most seven, and the unique signature of word zero excludes rank six). The affine sign constraint, value one on every difference, is consistent iff each relation on the pairs has even support, i.e. each word relation in the hyperplane has weight divisible by four. This holds for w=2 and 12, but w=14 contains a relation of weight six, excluding it. There are 2,835 and 675 matchings in the two live classes. Exactly 405 flats are obtained from both matchings: they have a four-word projection fiber with two plus and two minus words. The remaining 2,700 flats have ten two-word fibers. Deduplication is therefore essential.

## Trades in the two types

A hyperplane of the direction space yields two parallel halves of a flat. Their Gram tables agree exactly when its normal covector is absent from the nonzero differences of projected words. With nine projected positions there are 36 distinct differences; with ten there are 42. The replay below finds these exact counts for every flat. Thus the number of trades is 405(255−36)+2700(255−42)=663795. An unordered pair of halves determines its parent by union.

```js
const W=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const circuits=[[2,3,4,5],[7,9,8,0],[10,13,14,8],[6,18,19,0]];
const sig=W.map((_,i)=>circuits.reduce((a,c,j)=>a+(Number(c.includes(i))<<j),0));
const counts=Array.from({length:16},(_,i)=>sig.filter(x=>x===i).length);
const legal=counts.map((_,i)=>i).slice(1).filter(w=>counts.every((s,i)=>!((s+counts[i^w])%2)));
if(legal.join()!=="2,12,14")throw Error("parity");
const par=x=>{let b=0;while(x){x&=x-1;b^=1;}return b;};
const hist={},F=new Map(),tally={};
for(const w of legal){
 const odd=counts.some((_,i)=>!par(i&w)&&sig.filter(s=>par(i&s)).length%4);
 if(odd){if(w!==14)throw Error("relation");continue;}
 tally[w]=0;
 function go(R,L){
  if(R.length){const [a,...S]=R;for(const b of S)if([0,w].includes(sig[a]^sig[b]))go(S.filter(x=>x!==b),[...L,W[a]^W[b]]);return;}
  tally[w]++;let B=[];
  for(let n of L){
   let x=n|32768;
   for(const t of B){const j=31-Math.clz32(t&32767);if(x>>j&1)x^=t;}
   if(!(x&32767)){if(x)throw Error("inconsistent");continue;}
   const j=31-Math.clz32(x&32767);
   B=B.map(t=>t>>j&1?t^x:t).concat(x).sort((a,b)=>(b&32767)-(a&32767));
  }
  if(B.length!==7)throw Error("rank");
  const id=B.join();if(F.has(id)){F.set(id,F.get(id)+1);return;}F.set(id,1);
  const reduce=x=>{for(const t of B){const z=t&32767,j=31-Math.clz32(z);if(x>>j&1)x^=z;}return x;};
  const Q=[...new Set(W.map(reduce))];
  const d=new Set(Q.flatMap((x,i)=>Q.slice(0,i).map(y=>x^y))).size;
  const k=Q.length+":"+d;hist[k]=(hist[k]??0)+1;
 }
 go(W.map((_,i)=>i),[]);
}
if(tally[2]!==2835||tally[12]!==675||F.size!==3105||
   [...F.values()].filter(x=>x===2).length!==405||
   hist["9:36"]!==405||hist["10:42"]!==2700)throw Error("census");
```

## Maximum flats cannot touch the forced favorable cuts

In either live pairing type, the four A-circuit words 2,3,4,5 (signature 1) can pair only within A, since signatures 1 XOR 2=3 and 1 XOR 12=13 do not occur. Thus every mask in any maximum flat splits A exactly 2|2. [Nemenyi's ceiling score](https://github.com/eliottcassidy2000/math/blob/2e74f6d55049118c853c7395366736ab73853be7/research/nemenyi-gilbreath-row155-uniform-ceiling-forced-cut-inventory.md) is therefore zero on all 3,105 flats. In particular the 436 positive-score masks (at least 432 required at distance 2240) are unreachable by any of the 663,795 maximum-half trades. This does not restrict smaller trades.

To verify the broader coverage count, retain the first B for each id in the above replay in an array named flats, and append:
```js
let covered=0, missingNeutral=0, missingNonneutral=0;
for(let m=0;m<32768;m++){
 const bits=W.map(x=>par(m&x));if(bits.reduce((a,b)=>a+b,0)!==10)continue;
 const a=[2,3,4,5],b=[0,6,8,10,13,14,18,19];
 const score=a.reduce((s,i)=>s+b.reduce((t,j)=>t+(bits[i]^bits[j]),0),0)-16;
 if(flats.some(B=>B.every(x=>par(x&m)===1))){if(score)throw Error("score");covered++;}
 else if(score)missingNonneutral++;else missingNeutral++;
}
if([covered,missingNeutral,missingNonneutral].join()!=="4020,1542,442")throw Error("coverage");
```
