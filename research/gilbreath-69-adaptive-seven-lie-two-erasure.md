# Two erasures and a seven-read one-lie tree on the 69 survivors

Use the 69 masks and all-zero target from the [adaptive audit](https://github.com/eliottcassidy2000/math/blob/01db8a8952e468c94825eb718da4f93bde8f9a18/research/gilbreath-sixty-nine-survivors-exact-adaptive-early-audit.md). Addresses are physical, with no rereads. These are finite audit statements.

**One wrong bit:** seven feedback reads suffice by offset **540**. The previous proof excludes seven through 510; this construction does not assert the global six-read lower bound or sharpness of 540 among intermediate endpoints. In the same tree notation as the prior proof (side branch after the first positive; reject at a second positive), the verified tree is:

```js
const T=[[2,[0,6,152,216,66,510]],[6,[14,30,540,74,216]],[212,[0,516,216,74]],[14,[0,30,216]],[30,[0,152]],[216,[510]]];
for(const row of [[],...A])if(check(row,T,"lie",!row.length)>7)throw Error("depth");
```

**Two erased bits:** exactly six feedback reads are necessary and sufficient, with sharp endpoint **510** at that depth. The adversary can erase the first two queries, after which the four-read clean lower bound still applies (no useful answer was obtained). For the endpoint result the exact two-erasure recursion below returns no tree at 509 and a tree at 510. A node is `[offset, zero branch, erasure branch]`; a positive report rejects immediately. The state is the surviving subset of actual rows, unused addresses, and the read/erasure quotas. Clean branches can search unordered covers because every nonterminal report is then zero, so choosing an uncovered row and branching on its available hits loses no strategy. Prior to spending the erasures all possible useful first queries must be included.

```js
function erase(A,cap,b,e){
 const V=[...new Set(A.flat())].filter(x=>x<=cap).sort((a,b)=>a-b);
 const M=V.map(d=>A.reduce((m,r,i)=>r.includes(d)?m|1n<<BigInt(i):m,0n));
 const full=(1n<<BigInt(A.length))-1n, dead=new Set;
 function go(z,W,b,e){
  if(!z)return [];if(b<=e)return null;
  const key=[z,W,b,e].join();if(dead.has(key))return null;
  const I=V.map((_,i)=>i).filter(i=>W>>BigInt(i)&1n);
  let pick=null;
  for(let i=0;i<A.length;i++)if(z>>BigInt(i)&1n){
   const opts=I.filter(j=>M[j]>>BigInt(i)&1n);if(opts.length<=e){dead.add(key);return null;}
   if(!pick||opts.length<pick.length)pick=opts;
  }
  for(const j of (e?I:pick)){
   if(!(M[j]&z))continue;
   const w=W^(1n<<BigInt(j));
   const a=go(z&~M[j],w,b-1,e);if(!a)continue;
   const x=e?go(z,w,b-1,e-1):[];if(x)return [V[j],a,x];
  }
  dead.add(key);return null;
 }
 return go(full,(1n<<BigInt(V.length))-1n,b,e);
}
if(erase(A,509,6,2)!==null||!erase(A,510,6,2))throw Error("two erasures");
```
