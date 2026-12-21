# The 14-report two-error policy has sharp stopping depth 27

On the [128 actual-prime parity words at depth 25](https://github.com/eliottcassidy2000/math/blob/cb39126bca1bf0be1dcb9aeedceac253ba51eecc/research/weil-gilbreath-depth25-full-chord-fibre-and-optimal-prefixes.md), [14 adaptive reports are necessary even with arbitrary binary queries](https://github.com/eliottcassidy2000/math/blob/a4e1a299194c8a8f2c4e3aa3bc5e099b822af74a/research/nemenyi-gilbreath-depth25-two-lie-adaptive-fourteen.md). Here we pin the earliest stopping depth at that optimal budget: **depth 27 suffices and depth 26 is impossible**, even with arbitrary interleaving of those rows. This concerns named parity cells without rereads or raw observations. The 16-report [fixed shallow budget](https://github.com/eliottcassidy2000/math/blob/13d2899d17f89627a50e8d1cacc1c17267733f80/research/cauchy-gilbreath-depth27-two-lie-sixteen-shallow.md) is a different decoder.

## Seven readouts followed by a translated continuation

Start with (depth, zero-based position)
```
(25,7), (26,0), (26,1), (26,2), (26,5), (27,4), (27,6).
```
These seven affine forms identify a unique phase word when treated as honest; call that word the origin. Translate by this origin, inserting the proper XOR adjustment on each further reported cell. The first seven transcript bits in the translated model are all zero, but the earlier errors are not erased: their costs are recorded in the three discrepancy layers. The remaining seven attempts have a winning decision tree in this one normalized state. The replay constructs it, applies the inverse translation and checks all 13,568 word/fault combinations against the original prefix answers.

## A finite obstruction for *every* adaptive strategy ending at 26

Subtract the known affine offset, and answer zero for the first seven queries. The algorithm cannot finish earlier even on the honest zero branch: six or fewer linear forms leave a nonzero kernel on the seven-dimensional space. Along this branch the adaptive prefix is just some multiset of seven forms, with multiplicity bounded by the number of physical occurrences in the two rows. Its order has no effect on either discrepancy layers or the available menu. Copies of an identical form are interchangeable because faults are charged by report and no copy can be used twice.

Enumerate all **82,589** legal seven-form multisets, including dependent prefixes and repeats where allowed. Only **6,296** survive the transcript counting bound for seven remaining queries. For each survivor the exact two-branch recursion rejects every seven-query continuation. This is a universal adversarial-branch obstruction, not merely a search over systematic or noiselessly independent prefixes. Terminal success means at most one candidate, and a query is accepted only if both its feasible answer branches win. All weight prunes follow from the transcript bound; both call caps are checked not to have been reached.

The computation is about parity on a verified finite prime family. It makes no claim about recovering magnitude or the leading wall.

## Exact replay

```js
function solve(H=3,q=14,limit=500000){
 const pc32=x=>{x>>>=0;x-=((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24};
 const pc=x=>pc32(Number(x&0xffffffffn))+pc32(Number((x>>32n)&0xffffffffn))+pc32(Number((x>>64n)&0xffffffffn))+pc32(Number(x>>96n));
 const B=[Array.from({length:15},(_,i)=>[1,2,4,8,16,32,64,127][i%8])];
 for(let r=0;r<H;r++)B.push(B[r].slice(1).map((x,i)=>x^B[r][i]));
 const Q=B.flatMap((row,r)=>row.map((c,i)=>({r,i,c}))).filter(t=>t.c);
 const masks=Q.map(t=>Array.from({length:128},(_,a)=>a).reduce((m,a)=>m|((BigInt(pc32(a&t.c)&1))<<BigInt(a)),0n));
 const slots=Q.map((_,i)=>1n<<BigInt(i));
 const memo=new Map(), bin=t=>t*(t-1)/2;
 const W=(z,o,t,k)=>pc(z)*(1+k+bin(k))+pc(o)*(1+k)+pc(t);
 const children=(z,o,t,m)=>[[z&~m,(o&~m)|(z&m),(t&~m)|(o&m)],[z&m,(o&m)|(z&~m),(t&m)|(o&~m)]];
 let calls=0;
 function rec(z,o,t,A,k){
  if(++calls>limit)throw Error("limit");
  const p=z|o|t;if(!(p&(p-1n)))return true;
  if(!k||W(z,o,t,k)>2**k)return false;
  const key=[z,o,t,A,k].join();
  if(memo.has(key))return memo.get(key)>=0;
  let opts=[],seen=new Set();
  for(let i=0;i<Q.length;i++)if(A&slots[i]){
   const m=masks[i];if(seen.has(m))continue;seen.add(m);
   const C=children(z,o,t,m), w=C.map(v=>W(...v,k-1)), max=Math.max(...w);
   if(max<=2**(k-1))opts.push({C,i,max,w});
  }
  opts.sort((a,b)=>a.max-b.max||a.i-b.i);
  for(const o of opts){
   const A1=A^slots[o.i], [i,j]=o.w[0]>=o.w[1]?[0,1]:[1,0];
   if(rec(...o.C[i],A1,k-1)&&rec(...o.C[j],A1,k-1)){memo.set(key,o.i);return true;}
  }
  memo.set(key,-1);return false;
 }

 const A=(1n<<BigInt(Q.length))-1n,F=(1n<<128n)-1n;
 const ini=(P)=>{let z=F,o=0n,t=0n,R=A;
  for(const i of P){[z,o,t]=children(z,o,t,masks[i])[0];R^=slots[i];}
  return [z,o,t,R,q-P.length];
 };

 if(H===1){ const groups=[];
 for(let i=0;i<Q.length;i++){let g=groups.find(g=>Q[g[0]].c===Q[i].c);if(!g)groups.push(g=[]);g.push(i);}
 let checked=0,possible=0,win=null;
 function walk(i,P){
  if(P.length===7){
   checked++;
   const [z,o,t,R,k]=ini(P);
   if(W(z,o,t,k)<=2**k){possible++;if(rec(z,o,t,R,k))win=P.slice();}
   return;
  }
  if(i===groups.length)return;
  walk(i+1,P);
  for(let j=1;j<=groups[i].length&&j<=7-P.length&&!win;j++)walk(i+1,[...P,...groups[i].slice(0,j)]);
 }
 walk(0,[]);
 return {checked,possible,win,calls,states:memo.size};

 }
 const P=[[0,7],[1,0],[1,1],[1,2],[1,5],[2,4],[2,6]].map(([r,i])=>Q.findIndex(t=>t.r===r&&t.i===i));
 if(P.some(i=>i<0))throw Error('missing prefix cell');
 const vec=x=>P.reduce((m,i,j)=>m+((pc32(x&Q[i].c)&1)<<j),0);
 const inverse=Array(128).fill(-1);
 for(let x=0;x<128;x++){const a=vec(x);if(inverse[a]!==-1)throw Error('dependent prefix');inverse[a]=x;}
 const I=ini(P);if(!rec(...I))throw Error('no continuation');
 let tests=0;
 for(let x=0;x<128;x++)for(let a=0;a<=14;a++)for(let b=a+1;b<=15;b++){
  if(a>0&&b===15)continue;
  let first=vec(x);
  for(let j=1;j<=7;j++)if(a===j||b===j)first^=1<<(j-1);
  const origin=inverse[first];
  let [z,o,t,A,k]=I;
  while(pc(z|o|t)>1){
   const i=memo.get([z,o,t,A,k].join());
   if(i===undefined||i<0||!(A&slots[i]))throw Error('unproved branch');
   const n=15-k, bit=(pc32((x^origin)&Q[i].c)&1)^+(a===n||b===n);
   [z,o,t]=children(z,o,t,masks[i])[bit]; A^=slots[i]; k--;
  }
  if((z|o|t)!==(1n<<BigInt(x^origin)))throw Error('wrong decode');
  tests++;
 }
 return {tests,calls,states:memo.size,queries:Q.length};

}
const upper=solve(2,14,50000), lower=solve(1,14,6000000);
if(upper.tests!==13568||lower.checked!==82589||lower.possible!==6296||lower.win)
 throw Error("depth frontier");
console.log(upper,lower);
```
