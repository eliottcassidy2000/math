# Exactly twelve adaptive Selfridge probes with one wrong answer

Use the [noisy full-snapshot atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/79edcb538883a3cf291affdda0660ed7db7457ab), the [fixed-coordinate minimum](https://github.com/eliottcassidy2000/math/commit/af915487667c7723e9bf245b3c808848d69811df) and [adaptive exact-answer snapshots](https://github.com/eliottcassidy2000/math/commit/74e514ec96af4a7918af96750effed8abd9de229). On a promised valid 144-address XOR word **before evolution**, if one answer may be wrong and queries are adaptive named-coordinate reads (repeats allowed), the sharp worst-case budget is **12**.

For the lower bound, each column has 92 ones and 52 zeros: the valid family is invariant under address translation and each word has weight 23. After the first *yes* answer there are 92 candidates whose lie is still available and 52 whose lie is already spent. If ten questions remained, these candidates would require 92·11+52=1064 distinct answer transcripts, more than 2^10=1024. A candidate with one lie available gives 11 distinct continuations: lie at any of the ten successive query positions or never lie. Adaptivity doesn't identify two of these continuations because their first discrepancy occurs at the designated lie step. This rules out eleven.

For the upper bound, keep disjoint masks L,U of candidates with the lie still live or already used. For a query with yes-column Q, replace these by (L∩Q, (U∩Q)∪(L\Q)) on a yes answer, and the complementary version on no. Two branches must each succeed. With k reads left the necessary capacity is (k+1)|L|+|U|≤2^k. The replay finds a twelve-read tree after 140,658 recursive calls (including the one failed eleven-budget test); the cutoff is never reached. A true recursive result is an explicit decision tree witness. This is not the twelve-read undated-phase result: here time is known and the obstruction is an adversarial bit flip.

```js
const M=[2,4,3,12,18,36,9], F=(1n<<36n)-1n;
const R=M.map(m=>Array.from({length:m},(_,r)=>{let z=0n;for(let i=r;i<36;i+=m)z|=1n<<BigInt(i);return z;}));
const W=[];
function gen(i,or,xor,labels){if(i<R.length){for(let j=0;j<R[i].length;j++)gen(i+1,or|R[i][j],xor^R[i][j],[...labels,j]);return;}if(or===F)W.push([xor,labels]);}
gen(0,0n,0n,[]);
const step=x=>((x<<1n)&F)^(x>>35n)^(x>>1n)^((x&1n)<<35n);
const pop=x=>{let c=0;while(x){x&=x-1n;c++}return c;};
const stats=W.map(([x])=>x);
const D=[...new Set(stats.flatMap((x,i)=>stats.slice(i+1).map(y=>x^y)))];

const cols=Array.from({length:36},(_,i)=> stats.reduce((m,w,j)=>w>>BigInt(i)&1n?m|1n<<BigInt(j):m,0n)), full=(1n<<144n)-1n;
let count=0,timeout=false;const cap=250000;
const memo=new Map();
function can(L,U,k){
 if(++count>cap){timeout=true;return false}
 const n=pop(L),m=pop(U);
 if(n+m<=1)return true;
 if((k+1)*n+m>2**k||!k)return false;
 const key=L.toString(36)+":"+U.toString(36);if((memo.get(key)??-1)>=k)return false;
 const opts=[], seen=new Set();
 for(const Q of n===144?[cols[0]]:cols){
  const L1=L&Q,L0=L^L1,U1=(U&Q)|L0,U0=(U&~Q)|L1;
  if(L1===L&&U1===U||L0===L&&U0===U)continue;
  const w1=k*pop(L1)+pop(U1),w0=k*pop(L0)+pop(U0);
  if(Math.max(w0,w1)>2**(k-1))continue;
  const kk=L1.toString(36)+":"+U1.toString(36);if(seen.has(kk))continue;seen.add(kk);
  opts.push(w0>w1?[w0,L0,U0,L1,U1]:[w1,L1,U1,L0,U0]);
 }
 opts.sort((a,b)=>a[0]-b[0]);
 for(const [,a,b,c,d] of opts){if(can(a,b,k-1)&&can(c,d,k-1))return true;if(timeout)return false}
 memo.set(key,Math.max(memo.get(key)??-1,k));return false;
}
for(const k of [11,12,13]){let b=can(full,0n,k);console.log([k,b,count,memo.size,timeout]);if(b||timeout){if(!b||k!==12||timeout)throw Error('tree');break}}

```
