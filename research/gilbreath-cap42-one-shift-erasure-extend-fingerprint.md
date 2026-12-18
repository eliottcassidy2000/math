# Repair the cap-42 fingerprint against one erased common shift

Keep the unique smallest-ceiling clean fingerprint {11,13,17} for the [113 fixed moment aliases](https://github.com/eliottcassidy2000/math/blob/cfaf5f7f1612ce8d3755df5266a8f3a55f06f195/research/gilbreath-cap42-prime-flag-fingerprints-for-all-moment-aliases.md). Here erasure removes an entire named offset and all its prime flags. A pair needs to differ in at least two offsets, regardless of how many primes distinguish it at one offset.

Even with every shift, the original bank gives only one distinguishing offset on five pairs. **No single additional prime can repair it**, with no prime ceiling assumed. With two additional prime names the least ceiling is 29; at that ceiling exactly the added pairs {19,29} and {23,29} work on all shifts. They need respectively nine and ten shifts. There are six nine-shift choices for the first bank and 26 ten-shift choices for the second. For example {0,2,42,54,150,152,222,270,294} works with the first bank. This optimizes extensions of the original bank, not replacements of it.

## Exact replay

Use A,H,S,U and pc from the clean-fingerprint replay, where S maps each word to its proper-divisor flag mask by prime. Testing only the union of proper prime factors is exhaustive: no other prime distinguishes any pair. Work with one bit mask per offset, then maintain masks of pairs separated at least once and at least twice.

```js
const ps=[...new Set([...S.values()].flatMap(x=>[...x.keys()]))].sort((a,b)=>a-b);
const rows=p=>H.map((_,j)=>A.reduce((m,[x,y],i)=>
 (((S.get(x).get(p)??0)^(S.get(y).get(p)??0))>>j&1)?m|(1n<<BigInt(i)):m,0n));
const R=new Map(ps.map(p=>[p,rows(p)])), base=H.map((_,j)=>[11,13,17].reduce((s,p)=>s|R.get(p)[j],0n));
function two(D,z=65535){
 let a=0n,b=0n;for(let w=z;w;w&=w-1){const m=D[31-Math.clz32(w&-w)];b|=a&m;a|=m;}
 return b;
}
if(pc(U^two(base))!==5)throw Error('clean failure');
const extras=ps.filter(p=>![11,13,17].includes(p));
for(const p of extras)if(two(base.map((m,j)=>m|R.get(p)[j]))===U)throw Error('single repair');
const out=[];
for(const p of extras.filter(p=>p<=29))for(const q of extras.filter(q=>p<q&&q<=29)){
 const D=base.map((m,j)=>m|R.get(p)[j]|R.get(q)[j]);if(two(D)!==U)continue;
 let k=17,n=0;
 for(let z=1;z<65536;z++){const t=pc(BigInt(z));if(t>k||two(D,z)!==U)continue;
  if(t<k){k=t;n=0;}n++;
 }
 out.push([p,q,k,n]);
}
if(JSON.stringify(out)!=='[[19,29,9,6],[23,29,10,26]]')throw Error('repair scan');
```

The same labeled shift can be the only witness at several primes; counting prime differences instead of shift differences would overstate its fault tolerance. This is an identification result on the fixed finite profile, not a primality test.
