# All bridge phases of the span-116 ladder, and an actual-prime census at six bits

For q=2^s, s≥3, use the [span-116 seeded ladder](https://github.com/eliottcassidy2000/math/blob/9c885d17a66d545211028cbda01729669e09cb4c/research/gilbreath-span116-seed-dyadic-ladder-and-sharp-wheel.md), with half-offset sets A=(0,3,9,q+16,q+17,q+20), B=(0,3,9,16,q+17,q+20), and shift the second set by q+20+g. The source gives each smallest positive g. The following gives **all** allowed bridge classes, a shorter local certificate, and rules out overlapping versions of these same two tapes.

No bridge is possible if s=0 or 1 mod 4. Otherwise apply the following independent residue conditions, using the order in each table entry as A→B / B→A:
```
mod 3:
  s even       2 / 1
  s odd        2 / 2

mod 5:
  s=2 mod 4    1 / 1
  s=3 mod 4    {1,2} / {2,3}

mod 7:
  s=1 mod 3    {1,6} / {4,6}
  otherwise    unrestricted on both sides.
```
Hence the bridge wheel is already complete at modulus **105**, not 1155. The admissible counts per 105 residues are 2 or 7 for allowed even exponents and 4 or 14 for allowed odd exponents (the smaller count is s=1 mod 3). The 7-test alone is responsible for the larger-minimum rows in the original table. It does not affect the s=6 minima g=1 in reverse order and g=11 in forward order.

To verify the table use the size of the union of the residue sets. Modulo 3, q=1 gives A={0,2}, B={0,1}, and end q+20=0, while q=2 gives A=B={0,1} and end 1. In each case the two two-element sets must coincide after translation to avoid covering F_3. Modulo 5 evaluate q∈{1,2,4,3}; exactly the stated phase choices avoid covering F_5. Modulo 7 evaluate q∈{1,2,4}; only q=2 has any bridge restriction. For p=11, as q ranges from 1 to 10 the within-window residue-set sizes are (6,6),(5,5),(5,5),(5,6),(4,4),(5,6),(6,5),(5,5),(5,6),(6,5). Thus only q=1 could cover 11. There the two sizes are six but their intersections over the eleven translates are 5,3,3,3,4,2,3,4,3,3,3, so even that case covers at most ten. At all primes larger than 11 the twelve marks are too few to cover; parity is automatic.

The only way to share a prime gap in a consecutive realization is to share the final half-gap 3 of one window with the initial half-gap 3 of the other. Indeed suffix/prefix matches of length 2–4 already fail at their first element, and equality of whole windows fails in the interior. That puts g=−3; merely sharing the endpoint puts g=0. Both are excluded by the mod-3 test for either orientation, at every rung. There is no small-start exception: the primes cannot start at 2 because all differences are even, or at 3 because the first required gap of six would skip 5. The span-338 minimum is therefore sharp *within this ladder* even when overlaps are permitted; no broader six-bit lower bound is asserted.

## Exact six-bit census for the two minimal-bridge tapes

An all-phase endpoint scan through 10^12 found exactly three starts where all twelve marked offsets are prime: one on the reverse span-338 tape and two on the forward span-358 tape. **None is consecutive.** This search did not restrict the omitted integers to be preblocked by small factors.

| Span | Admissible phases mod 510510 | Starts >1000 on those phases | Survive the marked-site sieve through 997 | All marked sites prime | No extra primes |
|---:|---:|---:|---:|---:|---:|
| 338 | 154 | 301659124 | 8628 | 1 | 0 |
| 358 | 120 | 235059060 | 11804 | 2 | 0 |

- Span 338, start 276,200,573,651: extra prime offsets 92, 98, 122, 132, 246, 282, 288, 302, 318.
- Span 358, start 66,593,102,461: extra prime offsets 42, 96, 106, 216, 228, 238, 246, 298, 316, 322, 342.
- Span 358, start 820,027,971,571: extra prime offsets 12, 22, 58, 172, 198, 210, 282, 298, 328, 330.

The reverse match has four intruders in the first long gap and five in the second. Its complete list of consecutive half-gaps is (3,6,7,30,3,12,5,15,3,1,3,6,29,18,3,7,8,6,1,3). In particular, it cannot be salvaged into a six-bit collision of different actual first drops within that same interval: all half-gaps are less than 64, so equal residues would require identical words. This is a different, larger tape than the [span-324 all-phase census](https://github.com/eliottcassidy2000/math/blob/be6970c50fcdb824089821d5f0a0a62b6d0d18a8/research/littlewood-gilbreath-actual-span180-optimum-and-span324-all-phase-exclusion.md); the present result does not exclude other bridges, all six-bit tapes, or starts beyond the bound.

The replay sieves odd starts up to 1000 directly. For higher starts it covers every marked-site-admissible class of the 17-wheel, sieving the quotient through 997. Strong base two is used only to reject; every accepted marked or unmarked prime is decided by trial division with primes through 10^6.

```js
const tapes=[[338,[0,6,18,32,162,168,170,176,188,330,332,338]],[358,[0,6,18,160,162,168,190,196,208,222,352,358]]];
const X=1_000_000_000_000,M=510510,K=19*23*29,B=32768;
const sieve=new Uint8Array(1+Math.floor(Math.sqrt(X))),P=[];
for(let p=2;p<sieve.length;p++)if(!sieve[p]){P.push(p);if(p*p<sieve.length)for(let j=p*p;j<sieve.length;j+=p)sieve[j]=1;}
function prime(x){for(let p of P){if(p*p>x)return x>1;if(x%p===0)return x===p;}return x>1;}
function probable(x){let q=BigInt(x),d=q-1n,z=0;while(!(d&1n)){z++;d>>=1n;}let a=2n,v=1n;for(;d;d>>=1n,a=a*a%q)if(d&1n)v=v*a%q;if(v===1n||v===q-1n)return true;while(--z>0){v=v*v%q;if(v===q-1n)return true;}return false;}
let results=[];
for(const [span,T] of tapes){
 let phase=[0],mod=1,counts=[0,0,0],hits=[];
 const mark=new Set(T);
 function visit(x){if(!T.every(n=>(x<=1000||probable(x+n))&&prime(x+n)))return;counts[2]++;let extra=[];for(let h=0;h<=span;h+=2)if(!mark.has(h)&&prime(x+h))extra.push(h);hits.push({x,extra});}
 for(let x=3;x<=1000;x+=2)visit(x);
 for(const p of [2,3,5,7,11,13,17]){let f=new Set(T.map(n=>(p-n%p)%p));phase=phase.flatMap(a=>Array.from({length:p},(_,j)=>a+j*mod).filter(b=>!f.has(b%p)));mod*=p;}
 const aux=P.filter(p=>p>17&&p<=997).map(p=>{let inv=1;while((M*inv)%p!==1)inv++;return [p,inv,[...new Set(T.map(n=>((p-n%p)*inv)%p))]];}); 
 for(const phase0 of phase){const x=phase0+(phase0<=1000?M:0),len=Math.floor((X-span-x)/M)+1;counts[0]+=len;const pat=new Uint8Array(K+B),F=new Uint8Array(B),hi=[];
  for(let i=0;i<aux.length;i++){const [p,inv,H]=aux[i];const offsets=H.map(r=>(r-(x%p)*inv%p+p)%p);if(i<3){for(const h of offsets)for(let j=h;j<pat.length;j+=p)pat[j]=1;}else hi.push([p,offsets]);}
  for(let t=0;t<len;t+=B){const blk=Math.min(B,len-t);F.set(pat.subarray(t%K,t%K+blk));
   for(const [p,c] of hi)for(let j=0;j<c.length;j++){let a=c[j];for(;a<blk;a+=p)F[a]=1;c[j]=a-blk;}
   for(let j=0;j<blk;j++)if(!F[j]){counts[1]++;visit(x+(t+j)*M);}
  }
 }
 results.push({span,T,counts,hits,phase:phase.length});console.log(results.at(-1));
}
```
