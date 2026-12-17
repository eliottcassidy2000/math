# First failure of the original three-cubic 64-clock bank: 7937

The fixed bank (1,2), (1,4), (3,22) first fails in characteristic **7937**. Take primitive root **7083 mod 7937** and positive-bit antiperiodic half-mask **3691134904** (bit i=1 means f_i=+1). The singleton and the three cubics have raw sums 0, 0, 15874, 15874, where each root power is represented in 0,...,7936 before summing. In particular all vanish in the field. This is a counterexample to this specific bank in all characteristics, not a failure of every bank or of the continuous conjecture.

For minimality, use [the independently derived 29 residue classes](https://github.com/eliottcassidy2000/math/blob/4cf12cad7a74dfbeb9c399a55dd038723eab2c3e/research/lonely-runner-64-phase-three-cubics-most-characteristics.md) ([norm and packet replay](https://github.com/eliottcassidy2000/abstract-structures/blob/47ce8c645df18329266d6fecddb4ef7655c871e1/research/lonely-runner-cubic-64-bank-uniform-29-prime-classes.md)) and check the 91 primes in the remaining classes 1,31,63 mod 64 up through the witness. This includes quadratic extensions for the nonsplit roots, not just primes with an order-64 element in the base field. In each field choose a primitive root z, enumerate all singleton-zero masks by exact subset-sum joins, and retain one per 64-element twisted translation orbit. Primitive roots z^h are accounted for by multiplying offsets by odd h mod 32, as in [the original three-field census](https://github.com/eliottcassidy2000/abstract-structures/blob/130a19da8d62e98012a9c126c9c5176136f69350/research/lonely-runner-64-phase-three-cubics-f193-all-roots.md). At the first bad prime the reference root is 151; reindex the witness by i↦15i to get the mask and root above.

The distinction between a pointwise test, a shared family mask, and field-changing transport echoes the [Petersen pentagon signs](https://github.com/eliottcassidy2000/math/blob/2cdd5c12c4a3ae197c72744e195b34c15edc4879/research/petersen-pentagon-xor-noisy-boolean-code.md), [aliquot inverse fiber compression](https://github.com/eliottcassidy2000/math/blob/2cdd5c12c4a3ae197c72744e195b34c15edc4879/05-knowledge/results/session141_metric_aliquot_square_paths_20261102/independent/checkpoint1/check.py), and the [shared phase finite-clock model](https://github.com/eliottcassidy2000/abstract-structures/blob/510c260f291714c185ed6e010455594b2960ff5b/research/gilbreath-period37-six-frame-shared-rotation.md).

## Replay

```javascript

const twist=(m,a)=>(m>>>a)|(~m<<(32-a)), mod=(a,p)=>(a%p+p)%p;
function generic(p,d){
 let n=2;const pow=(a,k)=>{let v=1;for(;k;k>>=1,a=a*a%p)if(k&1)v=v*a%p;return v};while(pow(n,(p-1)>>1)!==p-1)n++;
 const mul=([a,b],[c,d])=>[(a*c+n*b*d)%p,(a*d+b*c)%p];
 const P=(a,k)=>{let v=[1,0];for(;k;k>>=1,a=mul(a,a))if(k&1)v=mul(v,a);return v};
 let z;
 if(d===1){for(let a=2;!z;a++)if(pow(a,32)===p-1)z=[a,0]}
 else for(let j=2;!z;j++){const x=P([j%p,Math.floor(j/p)+1],(p*p-1)/64),v=P(x,32);if(v[0]===p-1&&v[1]===0)z=x}
 const w=[[1,0]];for(let j=1;j<32;j++)w.push(mul(w.at(-1),z));
 const tt=[0,1].map(j=>w.reduce((s,x)=>s+x[j],0)*((p+1)>>1)%p);
 const tab=Array.from({length:2},()=>[new Uint16Array(65536),new Uint16Array(65536)]);
 for(let k=0;k<2;k++)for(let b=1;b<65536;b++){const u=b&-b,i=k*16+31-Math.clz32(u);for(let j=0;j<2;j++)tab[k][j][b]=(tab[k][j][b^u]+w[i][j])%p;}
 const [A,B]=tab, G=new Map();for(let b=0;b<32768;b++){const k=B[0][b]+p*B[1][b];if(!G.has(k))G.set(k,[]);G.get(k).push(b)}
 const isZero=m=>[0,1].every(j=>(A[j][m&65535]+B[j][m>>>16])%p===tt[j]);
 const bank=Array.from({length:16},(_,i)=>[[1,2],[1,4],[3,22]].map(([a,b])=>[a*(2*i+1)%32,b*(2*i+1)%32]));
 const shift=new Int32Array(32);let count=0;
 for(let a=0;a<65536;a++)for(const b of G.get(mod(tt[0]-A[0][a],p)+p*mod(tt[1]-A[1][a],p))??[]){
  const m=a|(b<<16);let ok=true;for(let s=1;s<32;s++){let x=twist(m,s);shift[s]=x;if(x<0)x=~x;if(x<m){ok=false;break}};
  if(!ok)continue;count++;
  for(let i=0;i<16;i++)if(bank[i].every(([a,b])=>isZero(m^shift[a]^shift[b])))return {p,z,count,bad:[m>>>0,2*i+1]};
 }
 return {p,z,count,bad:null};
}

const cap=7937, P=[];
for(let p=3;p<=cap;p+=2)if([1,31,63].includes(p%64)&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(k=>p%k))P.push(p);
const results=P.map(p=>generic(p,p%64===1?1:2)), bad=results.filter(x=>x.bad);
if(results.length!==91||bad.length!==1||bad[0].p!==7937||bad[0].bad.join()!=="149625294,15")throw Error(JSON.stringify({count:results.length,bad}));
console.log(bad);
```

## The first two fixed patterns cannot be repaired by replacing just the third

Restrict to the 155 translation classes of genuine triples with three distinct offsets; a translated shape changes the evaluated correlator only by a nonzero root factor, and changing an offset by 32 only changes a sign. A pattern with repeated offsets reduces to the singleton up to a shift and cannot help. Now fix (1,2) and (1,4). For every singleton-zero mask in each residual field, at each transported root where both fixed cubics vanish, discard every possible third class that also vanishes. The first eliminations among the 155 classes are: 31 at p=31, 34 at p=191, 80 at p=193, 5 at p=257, 1 at p=449, and the last 4 at p=7937. It suffices to consider those six fields for the impossibility; other characteristics cannot repair a failed bank.

For the final four, the exact direct witnesses are:
```
[[3,22],7083,3691134904,[0,0,15874,15874]]
[[5,11],6230,158878290,[-15874,47622,47622,-31748]]
[[5,12],6230,762010194,[0,-15874,-31748,0]]
[[8,18],3604,1251322710,[0,15874,0,15874]]
```
Each row is [third offsets, root, mask, raw sums for singleton/first/second/third].

To replay the elimination, use the same field and translate enumeration as above, replacing the last test with a loop over surviving third classes whenever the first pair is zero. Run the following independently:

```javascript

const twist=(m,a)=>(m>>>a)|(~m<<(32-a)), mod=(a,p)=>(a%p+p)%p;
function generic(p,d,alive){
 let n=2;const pow=(a,k)=>{let v=1;for(;k;k>>=1,a=a*a%p)if(k&1)v=v*a%p;return v};while(pow(n,(p-1)>>1)!==p-1)n++;
 const mul=([a,b],[c,d])=>[(a*c+n*b*d)%p,(a*d+b*c)%p];
 const P=(a,k)=>{let v=[1,0];for(;k;k>>=1,a=mul(a,a))if(k&1)v=mul(v,a);return v};
 let z;
 if(d===1){for(let a=2;!z;a++)if(pow(a,32)===p-1)z=[a,0]}
 else for(let j=2;!z;j++){const x=P([j%p,Math.floor(j/p)+1],(p*p-1)/64),v=P(x,32);if(v[0]===p-1&&v[1]===0)z=x}
 const w=[[1,0]];for(let j=1;j<32;j++)w.push(mul(w.at(-1),z));
 const tt=[0,1].map(j=>w.reduce((s,x)=>s+x[j],0)*((p+1)>>1)%p);
 const tab=Array.from({length:2},()=>[new Uint16Array(65536),new Uint16Array(65536)]);
 for(let k=0;k<2;k++)for(let b=1;b<65536;b++){const u=b&-b,i=k*16+31-Math.clz32(u);for(let j=0;j<2;j++)tab[k][j][b]=(tab[k][j][b^u]+w[i][j])%p;}
 const [A,B]=tab, G=new Map();for(let b=0;b<32768;b++){const k=B[0][b]+p*B[1][b];if(!G.has(k))G.set(k,[]);G.get(k).push(b)}
 const isZero=m=>[0,1].every(j=>(A[j][m&65535]+B[j][m>>>16])%p===tt[j]);
 const bank=Array.from({length:16},(_,i)=>[[1,2],[1,4],[3,22]].map(([a,b])=>[a*(2*i+1)%32,b*(2*i+1)%32]));
 const shift=new Int32Array(32);let count=0, collisions=0;
 for(let a=0;a<65536;a++)for(const b of G.get(mod(tt[0]-A[0][a],p)+p*mod(tt[1]-A[1][a],p))??[]){
  const m=a|(b<<16);let ok=true;for(let s=1;s<32;s++){let x=twist(m,s);shift[s]=x;if(x<0)x=~x;if(x<m){ok=false;break}};
  if(!ok)continue;count++;
  for(let i=0;i<16;i++)if(bank[i].slice(0,2).every(([a,b])=>isZero(m^shift[a]^shift[b]))){
   collisions++;const h=2*i+1;
   for(const x of alive)if(x[2]===0&&isZero(m^shift[x[0]*h%32]^shift[x[1]*h%32]))x[2]=p;
  }
 }
 return {p,z,count,collisions};
}

function rep(a,b){return Math.min(a*32+b,(b-a)*32+32-a,(32-b)*32+32-b+a)}
const S=new Set();
for(let a=1;a<32;a++)for(let b=a+1;b<32;b++)S.add(rep(a,b));
const alive=[...S].sort((a,b)=>a-b).map(x=>[x>>>5,x&31,0]);
for(const p of [31,191,193,257,449,7937])generic(p,p%64===1?1:2,alive);
const hist=alive.reduce((C,x)=>(C[x[2]]=(C[x[2]]??0)+1,C),{});
if(JSON.stringify(hist)!=='{"31":31,"191":34,"193":80,"257":5,"449":1,"7937":4}')throw Error(JSON.stringify(hist));
```
