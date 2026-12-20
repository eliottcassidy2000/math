# A 26-prime composite guard for the 15-gap q=13 template

[Neményi's first-blocker-5 classification](https://github.com/eliottcassidy2000/math/blob/2b2f13385f5985dd4532395fd3a423e7f5a04227/research/nemenyi-gilbreath-five-unit-first-blocker-five-complete.md) gives these marked offsets for q=13:

    0 28 58 60 64 96 130 136 144 180 214 220 228 264 298 304

The generic Dickson-conditional adjacency construction attaches 289 distinct primes larger than 304 to the unmarked spots. Applying [the shared-wheel method](https://github.com/eliottcassidy2000/math/blob/3503a31c43e481888c23db9a93bea27bbe66a518/research/gauss-gilbreath-sparse-template-composite-crt-cost.md) gives an explicit **26-prime** guard, using only primes at most 109. Its 39-digit modulus and start are:

    M = 266851665270271498502093585650449746370
    x = 95646469101501087203646834456313241533    (mod M)

The primorial through 109 is not used: every prime has its own chosen residue class and several primes are omitted. Here is the exact guard, with pairs `[prime, forbidden offset residue]`:

    [[2,1],[3,2],[5,2],[7,6],[11,10],[13,9],[17,12],[19,2],[23,16],[31,1],[37,18],[41,24],[29,7],[43,18],[47,30],[59,7],[73,4],[71,13],[109,70],[103,88],[53,37],[61,51],[67,37],[79,59],[89,79],[83,32]]

All 289 unmarked offsets are covered; none of the 16 marks is hit. On the progression x+nM, for n≥0 every such unmarked number is greater than the prime dividing it. The marked forms remain admissible, since at primes dividing M their constant residues are nonzero, and at other primes the progression slope is invertible. Thus Dickson would give the claimed consecutive-prime realization. The certificate by itself does not prove that any of the 16 marked values on the progression is prime.

## Lower bound on how small the largest guard prime can be

No guard uses only primes ≤79. After inserting the unique safe residue classes at 2,3,5,7, exactly 53 offsets remain; every possible guard with primes ≤79 can be enlarged to contain these four classes. For the remaining primes, choose an uncovered offset with the fewest eligible classes, branch on the prime that will cover it, and remove all offsets in its residue class. Never use two classes for one prime. The sum of the largest remaining hit sizes per prime gives a valid failing bound. The exact search visits 177,987 nodes, with no solution. Consequently the smallest possible largest prime lies in [83,109]; the 26-prime count and the modulus are an upper construction, not optimality claims.

## Certificate and lower-bound replay

```js
const A=new Set([0,28,58,60,64,96,130,136,144,180,214,220,228,264,298,304]);
const G=[[2,1],[3,2],[5,2],[7,6],[11,10],[13,9],[17,12],[19,2],[23,16],[31,1],[37,18],[41,24],[29,7],[43,18],[47,30],[59,7],[73,4],[71,13],[109,70],[103,88],[53,37],[61,51],[67,37],[79,59],[89,79],[83,32]];
const x=95646469101501087203646834456313241533n,M=266851665270271498502093585650449746370n;
for(const [p,r] of G) if((x+BigInt(r))%BigInt(p))throw Error("CRT residue");
if(G.reduce((a,[p])=>a*BigInt(p),1n)!==M)throw Error("modulus");
for(let u=0;u<=304;u++)if(G.some(([p,r])=>u%p===r)===A.has(u))throw Error("cover "+u);
const P0=[[2,1],[3,2],[5,2],[7,6]];
for(const [p,r] of P0){
 const occupied=new Set([...A].map(a=>a%p));
 if(occupied.size!==p-1||occupied.has(r))throw Error("not unique");
}
const X=Array.from({length:305},(_,i)=>i).filter(i=>!A.has(i)&&!P0.some(([p,r])=>i%p===r));
const P=[11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79];
const O=P.map((p,i)=>{const bad=new Set([...A].map(x=>x%p)),g=new Map();
 for(let j=0;j<X.length;j++){const r=X[j]%p;if(!bad.has(r))g.set(r,(g.get(r)||0n)|(1n<<BigInt(j)));}
 return [...g].map(([r,b])=>({r,b,p,i}));});
const L=X.map((_,j)=>O.flat().filter(o=>o.b&(1n<<BigInt(j))));
const pop=x=>{let a=0;while(x){a++;x&=x-1n;}return a;};
let nodes=0;
function go(mask,used){
 nodes++;if(!mask)return true;let opts=null,small=Infinity;
 for(let q=mask;q;q&=q-1n){
  const j=(q&(-q)).toString(2).length-1;
  const Z=L[j].filter(o=>!(used&(1<<o.i)));
  if(Z.length<small){opts=Z;small=Z.length;if(!small)return false;}
 }
 if(small>1){
  let nominal=0;for(let i=0;i<P.length;i++)if(!(used&(1<<i)))nominal+=Math.max(0,...O[i].map(o=>pop(o.b&mask)));
  if(nominal<pop(mask))return false;
 }
 opts.sort((a,b)=>pop(b.b&mask)-pop(a.b&mask)||a.p-b.p);
 return opts.some(o=>go(mask&~o.b,used|(1<<o.i)));
}
if(X.length!==53||go((1n<<53n)-1n,0)||nodes!==177987)throw Error("cutoff replay "+nodes);
```
