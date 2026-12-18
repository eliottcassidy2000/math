# No one-exchange route to a 40-read Rule 30 bank from the named 41

The [41-read bank and pivot recurrence](https://github.com/eliottcassidy2000/math/blob/93b7fef58ac4d6d447893c47a68b6c4dea07068e/research/rule30-pivot41-nonconsecutive-phase-banks-and-autocorrelation-obstruction.md) correct one wrong report. The following exhaustive check rules out removing two reads and replacing them with any one phase class. There are 379 pairs of removals not immediately blocked by a distance-three pair losing two distinguishing coordinates; none can be repaired by one new read. This is a neighborhood result, not a 41-read lower bound.

A pair at original distance above four cannot fall below three after two deletions. Pairs at distance three or four match in at least one of five disjoint coordinate blocks. Enumerate only those bucket pairs, taking one representative under simultaneous half-period translation (which complements both words). A distance-three pair touched twice makes repair impossible. Otherwise a new column must separate exactly the pairs remaining at distance two; checking all phase offsets below the half-period suffices. Duplicate pair visits do not change any result.

```js
const off=[0,48453,17403,50379,42585,14969,56410,112827,19209,111829,38155,283,13077,118237,583,117344,35504,31126,6298,59389,114523,76734,80721,39473,108232,34053,22281,44258,64970,106855,4102,116743,110037,77776,65437,75250,105056,68398,28914,102997,130134];
const L=131072,H=L/2,mask=L-1,W=new Uint8Array(L),
      lo=new Uint32Array(L),hi=new Uint32Array(L);
let x=1n;
for(let i=0;i<L;i++){
 W[i]=Number(x>>41n&1n);
 x=(x^((x<<1n)|(x<<2n)))&((1n<<42n)-1n);
}
if(!W.every((v,i)=>v!==W[(i+H)&mask]))throw Error('half period');
for(let i=0;i<L;i++)for(let j=0;j<41;j++)if(W[(i+off[j])&mask]){
 if(j<32)lo[i]|=1<<j;else hi[i]|=1<<(j-32);
}
function pop(x){
 x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);
 return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;
}
let T=new Map(),ban=new Set();
for(let block=0;block<5;block++){
 const B=Array.from({length:512},()=>[]);
 const get=i=>block===4?hi[i]:(lo[i]>>>(block*8))&255;
 for(let i=0;i<L;i++)B[get(i)].push(i);
 for(let i=0;i<H;i++)for(const j of B[get(i)]){
  if(j<=i)continue;
  const a=lo[i]^lo[j],b=hi[i]^hi[j];
  if(pop(a)+pop(b)>4||T.has(i*L+j))continue;
  const q=[];
  for(let k=0;k<41;k++)if(k<32?a>>k&1:b>>(k-32)&1)q.push(k);
  if(q.length<3)throw Error('old bank');
  if(q.length===3)for(let k=0;k<3;k++)for(let l=k+1;l<3;l++)ban.add(41*q[k]+q[l]);
  T.set(i*L+j,[i,j,q]);
 }
}
let count=0;
for(let k=0;k<41;k++)for(let l=k+1;l<41;l++){
 if(ban.has(41*k+l))continue; count++;
 const C=[...T.values()].filter(([i,j,q])=>q.length===3?
    (q.includes(k)||q.includes(l)):(q.includes(k)&&q.includes(l)));
 const rem=new Set(off.filter((_,i)=>i!==k&&i!==l).map(t=>t%H));
 for(let t=0;t<H;t++)if(!rem.has(t)&&C.every(([i,j])=>W[(i+t)&mask]!==W[(j+t)&mask]))
  throw Error('40-read witness '+[k,l,t]);
}
if(T.size!==1960||count!==379)throw Error('census');
```
