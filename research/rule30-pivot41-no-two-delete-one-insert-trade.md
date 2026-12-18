# No single-insertion trade takes this Rule 30 bank from 41 to 40

For the [explicit 41-read bank](https://github.com/eliottcassidy2000/math/blob/93b7fef58ac4d6d447893c47a68b6c4dea07068e/research/rule30-pivot41-nonconsecutive-phase-banks-and-autocorrelation-obstruction.md), deleting two offsets and inserting a different one cannot yield a 40-read one-lie decoder. This is a local obstruction for this bank, not a lower bound of 41 for all fixed banks.

A phase pair at Hamming distance three in the original bank must still have distance at least three. If the pair loses both deleted reads, one inserted read cannot repair it. If it loses exactly one, the inserted read must separate that pair. It suffices to enforce these necessary conditions against the 436 published distance-three pairs; no check of pairs initially farther apart is needed for the obstruction. Of 820 deletion pairs, 441 lose two reads on some critical pair. The other 379 each have empty intersection of allowable replacement offset classes, even before testing any originally distance-four pairs.

The half-period complement identifies reads modulo 65536 for all distances. Each of the four disjoint chunks below is an exact bucket; any distance-three pair shares at least one chunk. Thus every relevant witness is recovered. An insert reusing an existing offset class cannot evade the test: reusing a removed class gives a one-column deletion already known to fail, and a surviving class may also be included in the sweep if desired.

```js
const A=[0,48453,17403,50379,42585,14969,56410,112827,19209,111829,38155,283,13077,118237,583,117344,35504,31126,6298,59389,114523,76734,80721,39473,108232,34053,22281,44258,64970,106855,4102,116743,110037,77776,65437,75250,105056,68398,28914,102997,130134];
const L=1<<17,H=L>>1,cap=(1n<<42n)-1n,W=new Uint8Array(L);
let x=1n;for(let t=0;t<L;t++){W[t]=Number(x>>41n&1n);x=(x^((x<<1n)|(x<<2n)))&cap;}
if(!W.every((b,i)=>b!==W[(i+H)&(L-1)]))throw Error("half period");
const lo=new Uint32Array(L),hi=new Uint32Array(L);
for(let i=0;i<L;i++){
 for(let j=0;j<32;j++)lo[i]|=W[(i+A[j])&(L-1)]<<j;
 for(let j=32;j<41;j++)hi[i]|=W[(i+A[j])&(L-1)]<<(j-32);
}
function pc(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101>>>24);}
const seen=new Set(),crit=[],covered=Array.from({length:41},()=>new Uint8Array(41));
for(const [a,b] of [[0,11],[11,11],[22,10],[32,9]]){
 const buckets=Array.from({length:1<<b},()=>[]);
 for(let j=0;j<L;j++){
  const z=(a<32?lo[j]>>>a:hi[j])&((1<<b)-1),bucket=buckets[z];
  for(const i of bucket){
   const p=lo[i]^lo[j],q=hi[i]^hi[j],key=i*L+j;
   if(pc(p)+pc(q)!==3||seen.has(key))continue;
   seen.add(key);const s=[];
   for(let k=0;k<32;k++)if(p>>>k&1)s.push(k);
   for(let k=0;k<9;k++)if(q>>>k&1)s.push(k+32);
   crit.push([i,j,s]);for(const x of s)for(const y of s)covered[x][y]=1;
  }
  bucket.push(j);
 }
}
let outside=0;const old=new Set(A.map(t=>t%H));
for(let a=0;a<41;a++)for(let b=a+1;b<41;b++){
 if(covered[a][b])continue;
 outside++;
 let allowed=Uint32Array.from({length:H},(_,i)=>i).filter(t=>!old.has(t));
 for(const [u,v,s] of crit)if(s.includes(a)||s.includes(b)){
  allowed=allowed.filter(t=>W[(u+t)&(L-1)]!==W[(v+t)&(L-1)]);
  if(!allowed.length)break;
 }
 if(allowed.length)throw Error("necessary checks did not reject all inserts");
}
if(crit.length!==436||outside!==379)throw Error("unexpected census");
```

The natural next trade is deleting three and adding two, or optimizing a different 41-bank first. The certificate does not exclude either.
