# The cheapest wide three-block seam can already be trapped

Apply the [fixed-ratio continuation criterion](https://github.com/eliottcassidy2000/math/blob/d24c3c62a2426aa70be1f4e8374787c6fac138a6/research/gilbreath-admissible-infinite-train-extendibility-and-optimal-rate.md) to the [sharp three-block prefixes](https://github.com/eliottcassidy2000/math/blob/c91f91358ca62bfa90de3fb7918ced2583b8a1d3/research/gilbreath-three-mixed-masks-sharp-width-1024.md). In these optima F=C+5K=P and K=jQ with Q|P, so rad(K)|C if and only if every prime of j divides P. The global finite optimum need not satisfy this condition.

| Width | Least prime dividing K but not C | First complete block count at which that prime fills |
|---:|---:|---:|
| 8,16,32,64 | none | not trapped by a fixed-ratio prime |
| 128 | 543553 | 4247 |
| 256 | 1669 | 7 |
| 512 | 749051 | 1463 |
| 1024 | 42853 | 42 |
| 2048 | 714443 | 349 |
| 4096 | exists, not factored here | not computed |

If p obstructs continuation then every physical gap is C modulo p, a nonzero step; exactly p−1 gaps suffice to fill that wheel, independent of future masks and letters. The third column concerns these particular primes and does not claim that all shorter continuations exist. The b=8 pair (C,K)=(10,40) has the criterion directly; larger rows are exact replay of the prime strip.

**Sharp repair at b=128.** The trapped optimum has j=543553, a prime. The cheapest three-block prefix with an indefinite fixed-ratio continuation instead has j=543982=2·29·83·113, still with F=P and t=13. Its largest gap is
```
8032187910658986390866877452161126093546858004690
```
i.e. 2P+3503Q, as against 2P+71Q for the trapped one. The same low-wheel argument forces F/t to these same values below the repaired cap, and increasing K in Q units while stripping all primes of P proves minimality. This illustrates why extendibility must be tested on the ratio before freezing a finite optimum.

## Replay

```js

const prime=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>=2};
function one(b,extend=false){const ps=Array.from({length:3*b},(_,i)=>i+2).filter(prime),PL=ps.filter(p=>p<=b+1),PH=ps.filter(p=>p>b+1),P=PL.reduce((p,q)=>p*q,1);
const mod=(n,p)=>(n%p+p)%p;
function fullMask(p,F,K,t){
 let z=0, seen=new Uint8Array(p),ct=1;seen[0]=1;
 for(let j=0;j<3*b;j++){
 const step=j<b?(j&1?F-5*K:F-4*K):j<2*b?F:((t%3===2||!(j&1))?F+(t-5)*K:F-5*K);
 z=mod(z+step,p);if(!seen[z]){seen[z]=1;if(++ct===p)return true;}
 }
 return false;
}

const B=PL.reduce((p,q)=>p*BigInt(q),1n);

const t=13, Q=PL.filter(p=>p!==3&&fullMask(p,0,1,t)).reduce((p,a)=>p*BigInt(a),1n);
const base=B/(8n*Q), missing=PL.filter(p=>Q%BigInt(p)!==0n);
for(let e=1n;e<=100000n;e++){
 let j=base+e,K=j*Q,H=B+8n*K;
 if(5n*K>=B)throw Error("interval");
 if(K%3n===0n)continue;
 let z=j;for(const p of PL){const u=BigInt(p);while(z%u===0n)z/=u;}
 if(extend&&z!==1n)continue;
 if(PH.some(p=>{let pp=BigInt(p);return fullMask(p,Number(B%pp),Number(K%pp),t)}))continue;
 if(8n*H>=19n*B)throw Error("only t13 search not exhaustive");
 return [b,String(j),String(z),String(H)];
}
throw Error("no cap");}

const rows=[];
for(const [b,min] of [[16,0],[32,0],[64,0],[128,543553],[256,1669],[512,749051],[1024,42853],[2048,714443],[4096,-1]]){
 const [_,j,z,H]=one(b),v=BigInt(z);
 if(min===0&&v!==1n||min===-1&&v===1n)throw Error([b,z]);
 if(min>0){
  for(let d=2;d<=min;d++)if(v%BigInt(d)===0n&&d!==min)throw Error([b,d]);
  if(v%BigInt(min)!==0n)throw Error([b,min]);
 }
 rows.push([b,min,min>0?Math.ceil((min-1)/b):null]);
}
const r=one(128,true);
if(r[1]!=="543982"||r[2]!=="1"||r[3]!=="8032187910658986390866877452161126093546858004690")throw Error(r);
console.log({rows,extendible128:r});

```
