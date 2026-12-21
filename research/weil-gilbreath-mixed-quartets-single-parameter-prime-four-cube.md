# Sixteen marked Gilbreath tapes on one admissible prime grid

[Euclid's cap-11, 76-gap witness](https://github.com/eliottcassidy2000/math/blob/073d256d0aa0e49c6acb2854c70cfd0a67d0e755/research/euclid-gilbreath-mixed-quartets-shortest-all-prime-envelope.md) has sixteen branches with the same fourth row and a common 81-site envelope. [Hardy's bank](https://github.com/eliottcassidy2000/math/blob/6cc18c6a1e227674abd56e5c24c49678ae0827a9/research/hardy-gilbreath-mixed-quartets-sharp-shared-guard-bank.md) uses 36 common additional guards under fixed small-prime phases. The branches can be synchronized on **one** integer parameter, extending [Lagrange's checkerboard rectangle](https://github.com/eliottcassidy2000/math/blob/bfa96556df5e5f5fc9c97b8abbb832aa0c479d46/research/lagrange-gilbreath-checkerboard-single-parameter-prime-rectangle.md) to an additive four-dimensional grid.

For low-to-high bits b of the listed tape index, the four skipped half-offsets inside the envelope are its entries in (348,346), (345,343), (285,283), (282,280). Use primes 1277,1279,1283,1289 respectively, with the root phase minus twice the corresponding skipped offset. Each prime exceeds the physical diameter 1250 and hits just the chosen skip in the frame. The **same prime** handles both values of the bit; only its phase changes. The shared bank and the fixed initial phases handle all exterior points.

For every remaining prime at most 1232 choose one phase avoiding the common admissible envelope. CRT now produces roots `W k + r + sum_i b_i D_i`, with W the product of assigned primes: each phase is either constant or affine in exactly one bit. Lift each CRT coefficient from [0,W) by adding 8·2^i W to give disjoint blocks. Indeed the added coefficient exceeds the sum of preceding added coefficients by 8W, and the sum of earlier residual representatives is less than 3W.

Across sixteen blocks of 77 retained sites this gives **one admissible 1232-tuple**. Every prime dividing W avoids every selected form by construction; every other prime exceeds 1232. Under Dickson's conjecture infinitely many common k would give all sixteen consecutive-prime blocks at fixed displacements, with the identical prescribed fourth row. Guarded odd sites exceed their divisors for large k. This is not an actual prime occurrence. It needs 36 common and four selector guard primes beyond the phases through 81, matching the earlier composite-guard count per branch. Extra primes used solely to ensure admissibility of the retained tuple are not counted as guards.

The [composite guard atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/05c95c63245da882899d53dd1e3b802d165c4b2b/abstract-concepts/equal-read-diamonds-composite-guard-cost.md) separates the prime menu from phases; the [finite-core atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/divisor-bank-null-address-core.md) suggests freezing the other primes; the rectangle supplies the conversion from local guard selectors to an affine grid of roots. The argument applies to any finite admissible envelope with exterior guards and one independently skipped site from each binary pair.

## Replay
Append this to Hardy's linked replay:

```js
{
const pair=[[348,346],[345,343],[285,283],[282,280]], Q=[1277,1279,1283,1289];
const m=(x,p)=>(x%p+p)%p;
const P=new Map(Object.entries(phase).map(([p,r])=>[+p,[r,0,0,0,0]]));
for(const [p,A] of bank)P.set(p,[m(-2*A[0],p),0,0,0,0]);
for(let i=0;i<4;i++){
 let p=Q[i],[s,t]=pair[i],v=[m(-2*s,p),0,0,0,0];
 if(p<=1250||!isPrime(p)||P.has(p))throw Error("switch");
 v[i+1]=m(2*(s-t),p);P.set(p,v);
}
for(let p=2;p<=1232;p++)if(isPrime(p)&&!P.has(p)){
 let r=Array.from({length:p},(_,i)=>i).find(r=>U.every(s=>(r+2*s)%p));
 if(r===undefined)throw Error("phase");P.set(p,[r,0,0,0,0]);
}
const W=[...P.keys()].reduce((a,p)=>a*BigInt(p),1n);
function crt(j){
 let a=0n,b=1n;
 for(const [p,v] of P){let q=BigInt(p);while(a%q!==BigInt(v[j]))a+=b;b*=q;}
 return a;
}
const r=crt(0),D=Q.map((_,i)=>crt(i+1)+(8n<<BigInt(i))*W), forms=new Set();
let prev=-1251n;
for(let j=0;j<16;j++){
 let b=pair.map((_,i)=>j>>i&1),I=records[j].sites,a=r+D.reduce((u,v,i)=>u+BigInt(b[i])*v,0n);
 if(a<=prev+1250n)throw Error("overlap");prev=a;
 for(let s=0;s<=625;s++){
  let n=a+2n*BigInt(s),good=[...P.keys()].every(p=>n%BigInt(p)!==0n);
  if(good!==I.includes(s))throw Error("guard "+[j,s]);
  if(good)forms.add(n);
 }
}
if(forms.size!==1232)throw Error("number of forms");
}
```
