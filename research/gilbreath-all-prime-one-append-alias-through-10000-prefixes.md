# All-prime, one-coordinate Gilbreath aliases through 25,000 initial prefixes

For the first k actual primes, put S_k equal to the sum of their right-edge triangle entries. By the [single-edge threshold](https://github.com/eliottcassidy2000/math/blob/ea572a1fa954e2e4b054ada230c28089b432c8a7/research/gilbreath-pinned-prefix-exact-last-coordinate-collar.md), the unique positive-edge appends giving apices 1 and 3 are S_k+1 and S_k+3. Both have the same comparison and parity arrays. They both give all-prime rows iff those appends are twin primes.

An exact sieve gives 254 such prefixes for 2≤k≤10000. At k=2 and k=4, the smaller append is the actual next prime. In every other qualifying case both candidates skip primes. Example: after the first ten primes ending at 29, the candidates 41 and 43 give apices 1 and 3; the actual next prime is 31. After 101 (k=26), the candidates are 137 and 139; the next prime is 103. The latest qualifying k is 9934 and the maximum S_k is 114890. The larger append is never the actual next prime in this finite range, even without requiring the smaller one to be prime.

Extending the exact sieve through 25,000 initial prefixes gives **505** qualifying prefixes, latest k=24820 and maximum S_k=312534. The next-prime classifications are unchanged. The code below replays this larger bound.

Infinitely many such aliases of this orientation would imply infinitely many twin primes since S_k≥p_k. The converse does not follow. These are not counterexamples to Gilbreath, because the rows giving apex 3 skip primes.

```js
const cap=1000000,N=25000,a=new Uint8Array(cap+1);
for(let i=2;i*i<=cap;i++)if(!a[i])for(let j=i*i;j<=cap;j+=i)a[j]=1;
const p=[];for(let i=2;i<=cap&&p.length<N+1;i++)if(!a[i])p.push(i);
if(p.length!==N+1)throw Error("sieve too short");
const edge=new Int32Array(N),hits=[],next1=[],next3=[];let maxS=0;
for(let k=1;k<=N;k++){
  let u=p[k-1],S=u;
  for(let j=0;j<k-1;j++){const old=edge[j];edge[j]=u;u=Math.abs(u-old);S+=u;}
  edge[k-1]=u;
  if(S+3>cap)throw Error("unclassified");
  maxS=Math.max(maxS,S);if(k<2)continue;
  if(!a[S+1]&&!a[S+3])hits.push(k);
  if(S+1===p[k])next1.push(k);
  if(S+3===p[k])next3.push(k);
}
console.log(hits.length,hits.at(-1),maxS,next1,next3);
// 505 24820 312534 [2,4] []
```
