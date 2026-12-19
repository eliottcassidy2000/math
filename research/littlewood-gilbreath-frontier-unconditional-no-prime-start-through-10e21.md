# No prime realization of the cap-ten width-46 frontier through 10^21

None of the [four admitted 46-gap tapes](https://github.com/eliottcassidy2000/math/blob/9e29d8072660511c16786f7b3f3d72d8f59e4ff2/research/nemenyi-gilbreath-cap-ten-frontier-four-admissible-words.md) can occur on primes with start n≤10^21. In fact the 47 prescribed sites cannot all be prime, even allowing extra primes between them. Thus this excludes the whole bounded range, not just the starts covered by a particular [composite guard progression](./nemenyi-gilbreath-cap-ten-frontier-shared-adjacency-fence.md). It does not rule out any start above the cutoff and does not settle the Gilbreath wall at 2.

The [forced anchor restriction through 23](./littlewood-gilbreath-frontier-actual-anchor-separation-and-triplets.md) reduces the search to the residue lifts of one known progression for each orientation. Lift exactly through every prime up to 53. Modulo 53# = 32,589,158,477,190,044,730 the forward A (site 78) and its reverse each have 374,400 phases; B (site 82) and its reverse have 369,600. Enumerate every representative plus a nonnegative multiple of 53# up to the bound, and test the remaining small congruences. No probable-prime test or composite guarding assumption is needed.

| Marked sites avoid divisors through | A | B | reverse A | reverse B |
| --- | ---: | ---: | ---: | ---: |
| 53 | 11,488,435 | 11,341,168 | 11,488,406 | 11,341,126 |
| 59 | 4,089,188 | 3,844,448 | 4,089,251 | 3,844,451 |
| 97 | 7,268 | 6,970 | 7,416 | 7,205 |
| 199 | 5 | 2 | 6 | 5 |
| 499 | 0 | 0 | 0 | 0 |

For n>499 every divisor used is strictly less than every marked site and therefore proves compositeness. The small starts n≤499 are checked independently by direct trial division so that the case where a marked site equals its divisor is not lost. This is an exact finite computation on actual integers, not on synthetic prime tapes. The cutoff bounds *start*, not end.

## Replay (JavaScript with BigInt)

```js
function replay(){
const A=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],B=A.map(x=>x===78?82:x),reverse=a=>a.map(x=>292-x).reverse(),C=[A,B,reverse(A),reverse(B)], M=223092870,C0=[148333291,148333291,74759287,74759287];
const limit=10n**21n;
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
const P=Array.from({length:498},(_,i)=>i+2).filter(prime);
function build(O){
 const masks=P.map(p=>{const R=new Uint8Array(p).fill(1);for(const a of O)R[(p-a%p)%p]=0;return R;});
 let R=[0n],m=1n,j=0;const history=[];
 while(P[j]<=53){const p=P[j],mask=masks[j],P0=BigInt(p),tm=Number(m%P0),newR=[];
  for(const r of R){const rr=Number(r%P0);for(let t=0;t<p;t++)if(mask[(rr+t*tm)%p])newR.push(r+BigInt(t)*m);}
  R=newR;m*=P0;j++;history.push([p,R.length]);
 }
 const q=P[j], j0=j, mmod=P.map(p=>Number(m%BigInt(p))), sieve=P.map(()=>0);
 const count=P.map(()=>0);let phases=0, raw=0, min=limit;const survivors=[];
 for(const r of R){
   if(r>limit)continue;phases++;const tmax=Number((limit-r)/m);
   raw+=tmax+1;
   for(let j=j0;j<P.length;j++)sieve[j]=-1;
   const b=Number(r%BigInt(q)),dq=mmod[j0];
   for(let t=0,z=b;t<=tmax;t++,z=(z+dq)%q){
    if(!masks[j0][z])continue;count[j0]++;
    let k=j0+1;
    for(;k<P.length;k++){const p=P[k];if(sieve[k]===-1)sieve[k]=Number(r%BigInt(p));
      if(!masks[k][(sieve[k]+t*mmod[k])%p])break;count[k]++;
    }
    if(k===P.length){const u=r+BigInt(t)*m;if(u>BigInt(P.at(-1))){survivors.push(String(u));if(u<min)min=u;}}
   }
 }
 return {phases,m:String(m),raw,history,counts:P.flatMap((p,j)=>[59,61,71,97,199,499,997,1999].includes(p)?[[p,count[j]]]:[]),survivors}; 
}
for(const O of C)for(let n=1;n<=499;n++)if(O.every(o=>prime(n+o)))throw Error("small start");
const out=C.map(build);
if(out.some(a=>a.survivors.length||a.counts.at(-1)[1]!==0))throw Error("survivor");
return out;
}
console.log(replay());
```
