# The hub's joint compatibility reopens at depths 8, 9 and 10

The [empty six- and seven-return banks](https://github.com/eliottcassidy2000/math/blob/6bf2c2b5ad56f43a309b6c68ba287f2819db7cea/research/gilbreath-hub-depth-four-seven-joint-prime-banks.md) do **not** mark a last compatible depth. The depth-specific individually permissive bank admits explicit witnesses at eight, nine and ten full returns:

| depth | admissible word IDs in chronological order | nonautomatic-range permissive primes | endpoints |
| --: | :-- | --: | --: |
| 8 | 37, 3, 0, 24, 14, 1, 39, 25 | 173 | 1441 |
| 9 | 36, 24, 75, 36, 0, 5, 39, 2, 19 | 198 | 1621 |
| 10 | 72, 0, 3, 30, 0, 75, 50, 29, 12, 7 | 218 | 1801 |

These are distinct words. The first eight returns of the displayed ten-return word fail prime 211; the first nine fail 349. Thus even the new positive results do not come by forgetting later blocks of a single witness. All four primes appearing in the six- and seven-return obstructions (199, 223, 241, 263) leave the individually permissive bank by depth eight. They do not become satisfied.

## Verification

Regenerate `blocks` from the [named hub compiler](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md). In a single return and at fixed phase, each block can be chosen independently because its duration and advance are invariant. Therefore at p a depth m is individually permissive exactly when some initial phase r has a legal return at each r+60060j for 0≤j<m. In contrast, to check a *specific word*, take the union of its actual physical endpoint offsets across the m returns, project modulo p, and check that a residue is missing. These are independent checks: the code does not use the search's masks or decrement the requirement when a tested word fails. Primes above 180m+1 cannot be obstructive.

```js

function verify(m,fs){
 const V=blocks.filter(b=>b.length>1);
 let i=0;const O=new Set(Array.from({length:m},(_,j)=>blocks.flatMap(b=>b[b.length>1?fs[i++]:0].map(o=>o+60060*j))).flat());
 const primes=[];for(let p=2;p<=180*m+1;p++)if(primes.every(q=>p%q))primes.push(p);
 const rows=[],sub=[];
 for(const p of primes.filter(q=>q>13)){
   const clean=Array.from({length:p},(_,r)=>blocks.every(b=>b.some(a=>a.every(o=>(r+o)%p!==0))));
   const perm=clean.some((ok,r)=>ok&&Array.from({length:m},(_,j)=>j).every(j=>clean[(r+60060*j)%p]));
   if(!perm){sub.push(p);continue;}
   const hit=new Set([...O].map(o=>(p-o%p)%p));
   if(hit.size===p)throw Error("blocked by "+p);
   rows.push([p,p-hit.size]);
 }
 const words=Array.from({length:m},(_,j)=>fs.slice(5*j,5*j+5).reduce((s,k,i)=>s*V[i].length+k,0));
 return {words,bank:rows.length,tight:rows.filter(([,n])=>n===1),endpoints:O.size,away:[199,223,241,263].every(p=>sub.includes(p))};
}

const certificates={"8":[1,0,0,0,1,0,0,0,1,0,0,0,0,0,0,0,2,0,0,0,0,1,0,0,2,0,0,0,0,1,1,0,0,1,0,0,2,0,0,1],"9":[1,0,0,0,0,0,2,0,0,0,2,0,0,1,0,1,0,0,0,0,0,0,0,0,0,0,0,0,1,2,1,0,0,1,0,0,0,0,0,2,0,1,1,0,1],"10":[2,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,2,1,0,0,0,0,0,0,0,2,0,0,1,0,1,1,0,0,2,0,2,0,1,2,0,1,0,0,0,0,0,1,0,1]};
for(const [m,w] of Object.entries(certificates)) console.log(m,verify(+m,w));
```

This witnesses a nonmonotone local-global behavior under a changing family of tests. For a bank of primes held fixed, admissibility is of course prefix-closed. No result here is about actual runs of consecutive primes or an all-wheel witness.
