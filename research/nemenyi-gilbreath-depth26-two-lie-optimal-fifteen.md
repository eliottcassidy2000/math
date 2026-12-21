# Fifteen adaptive reports are necessary and sufficient at depth 26

On the [actual 128-member prime chord fibre](https://github.com/eliottcassidy2000/math/blob/cb39126bca1bf0be1dcb9aeedceac253ba51eecc/research/weil-gilbreath-depth25-full-chord-fibre-and-optimal-prefixes.md), recover the depth-25 parity lane despite two wrong named reports. The exact adaptive frontier is:

| deepest available row | minimum reports |
|---|---:|
| 25 | impossible |
| 26 | 15 |
| 27 or later | 14 |

At depth 25 the full report vector has distance three: flip phase seven and any other phase. Therefore no procedure restricted to that row can tolerate two bad reports. The [complete prefix obstruction](https://github.com/eliottcassidy2000/math/blob/17fa8c15abb5eec6cd920cfd08c927442b2d3c28/research/nemenyi-gilbreath-depth25-two-lie-optimal-depth27.md) excludes 14 attempts at depth 26 and gives a 14-attempt policy through depth 27. The 14 bound remains sharp regardless of later cells by the transcript count. [Euler's lane-length theorem](https://github.com/eliottcassidy2000/math/blob/cf2b021ffde928047ca2d1f60a9f1189e5d0f066/research/euler-gilbreath-two-row-two-lie-exact-lane-length.md) shows that the depth-26 decoder also needs all 15 base positions to be *available*, although it reads only some on each branch.

The new upper bound is the seven-cell opening
```
(25,1), (25,2), (25,4), (25,5), (26,0), (26,6), (26,7).
```
Rows are absolute and positions zero-based. These independent forms carry masks 2,4,16,32,3,63,126 in the seven free phase bits. Use the reported prefix to pick an origin and translate the remainder, retaining the prefix errors in the mismatch layers. There is an eight-query continuation using only unused cells from the same two rows. The search below finds it and replays every state against every placement of zero, one or two errors, for 128·121=15,488 cases. The full fixed budget in those two rows is [20](https://github.com/eliottcassidy2000/math/blob/1507ecfa765cd0a0e2fe4089e2013095063f590a/research/euclid-gilbreath-dyadic-two-row-all-fixed-faults.md).

The result is about phase parity, not integer heights or the leading wall.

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

 const P=[[0,1],[0,2],[0,4],[0,5],[1,0],[1,6],[1,7]].map(([r,i])=>Q.findIndex(t=>t.r===r&&t.i===i));
 if(P.some(i=>i<0))throw Error('missing prefix cell');
 const vec=x=>P.reduce((m,i,j)=>m+((pc32(x&Q[i].c)&1)<<j),0);
 const inverse=Array(128).fill(-1);
 for(let x=0;x<128;x++){const a=vec(x);if(inverse[a]!==-1)throw Error('dependent prefix');inverse[a]=x;}
 const I=ini(P);if(!rec(...I))throw Error('no continuation');
 let tests=0;
 for(let x=0;x<128;x++)for(let a=0;a<=q;a++)for(let b=a+1;b<=q+1;b++){
  if(a>0&&b===q+1)continue;
  let first=vec(x);
  for(let j=1;j<=7;j++)if(a===j||b===j)first^=1<<(j-1);
  const origin=inverse[first];
  let [z,o,t,A,k]=I;
  while(pc(z|o|t)>1){
   const i=memo.get([z,o,t,A,k].join());
   if(i===undefined||i<0||!(A&slots[i]))throw Error('unproved branch');
   const n=q+1-k, bit=(pc32((x^origin)&Q[i].c)&1)^+(a===n||b===n);
   [z,o,t]=children(z,o,t,masks[i])[bit]; A^=slots[i]; k--;
  }
  if((z|o|t)!==(1n<<BigInt(x^origin)))throw Error('wrong decode');
  tests++;
 }
 return {tests,calls,states:memo.size,queries:Q.length};
}
const a=solve(1,15,50000);
if(a.tests!==15488||a.queries!==29)throw Error("frontier");
console.log(a);
```
