# Fourteen adaptive reports correct two errors on the 128 actual-prime phase lanes

The [actual depth-25 chord fibre](https://github.com/eliottcassidy2000/math/blob/cb39126bca1bf0be1dcb9aeedceac253ba51eecc/research/weil-gilbreath-depth25-full-chord-fibre-and-optimal-prefixes.md) has 128 phase words, with all even-parity eight-phase patterns occurring and 15 named cells in each lane. The [fixed physical optimum is 15](https://github.com/eliottcassidy2000/math/blob/67a8ec4bc6f6df8a016c30c63bc8f67a28e1a413/research/gilbreath-two-lie-optimal-fifteen-read-physical-bank.md). The exact adaptive minimum is **14**, and the policy below needs no cell past depth **28**. The first query is depth 25, position zero. The earliest stopping depth for a 14-query policy is not settled here.

## Exact model and certificate

On a phase difference, the base masks are 1,2,4,8,16,32,64,127 and repeat. The known affine offset, if present, is subtracted from each report. At each next depth, generate the named parity readout by adjacent XOR, which follows from absolute difference modulo 2. Only the 54 physical sites through depth 28 are offered. A query is removed once used; equal masks at different sites are legitimate separate reports.

Use the [three-layer adaptive search](https://github.com/eliottcassidy2000/math/blob/83d41a97fbbcb01c25f0c78ed018b4c81ceb51d2/research/nemenyi-gilbreath-depth27-two-lie-feedback-twelve.md) with 128-bit state sets. The sets Z,O,T record zero, one and two discrepancies with the observed answers. If M is the matching set for the next answer, update to Z∩M, (O∩M)∪(Z−M), (T∩M)∪(O−M). With k future queries, discard a state only if its total transcript weight
```
|Z|(1+k+choose(k,2)) + |O|(1+k)+|T|
```
exceeds 2^k, or if no queries remain and more than one candidate survives. A winner is a query for which both answers have winning continuations. The bounded replay below finds a winner without hitting the bound, then checks all 128·106=13,568 actual phase-word and fault-placement combinations. It also checks that no required branch queries a used site.

For optimality, 13 arbitrary binary queries give no more than 8192 transcripts, but 128(1+13+78)=11776 are needed. For each candidate, put the two errors at any distinct slots, or use zero or one wrong answer; distinct choices first disagree at the earliest differing fault slot. Padding shorter decision paths preserves this counting bound. Thus even arbitrary binary feedback cannot do better.

This is an exact parity budget for the verified finite prime fibre, not integer recovery or a bound on the leading wall.

## Replay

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
 let ok;try{ok=rec(F,0n,0n,A,q)}catch(e){if(e.message!=="limit")throw e;return {H,q,calls,limited:true};}
 let tested=0;
 if(ok)for(let x=0;x<128;x++)for(let a=0;a<=q;a++)for(let b=a+1;b<=q+1;b++){
  if(a>0&&b===q+1)continue; // avoid counting single faults twice
  let z=F,o=0n,t=0n,R=A,k=q;
  while(pc(z|o|t)>1){
   const i=memo.get([z,o,t,R,k].join());
   if(i===undefined||i<0||!(R&slots[i]))throw Error('invalid decision');
   const n=q+1-k,bit=(pc32(x&Q[i].c)&1)^+(a===n||b===n);
   [z,o,t]=children(z,o,t,masks[i])[bit];R^=slots[i];k--;
  }
  if((z|o|t)!==(1n<<BigInt(x)))throw Error('invalid recovery');
  tested++;
 }
 return {H,q,ok,calls,states:memo.size,queries:Q.length,tested,first:Q[memo.get([F,0n,0n,A,q].join())]};
}
const r=solve(3,14,100000);
if(!r.ok||r.tested!==13568||128*(1+13+78)<=2**13)throw Error("frontier");
console.log(r);
```
