# Exact preblocking phases for the 168 bridge and the next two span targets

[Weil's span-168 preblocking certificate](https://github.com/eliottcassidy2000/math/blob/ff12ba1c5d097c5aaf90bc81ccde8da15f03b6e5/research/gilbreath-actual-168-support-sharp-preblocking-prime-59.md) gives an optimal wheel prime for the observed support. Counting every phase while allowing either of the two [physical bridge ports](https://github.com/eliottcassidy2000/math/blob/a93cda0906e54273e1b49f1ebcbe346fa9bf2497/research/gauss-gilbreath-168-two-port-bridge-wheel-anti-correlation.md) gives:

| ports kept, as physical offsets | phases at 53 | phases at 59 | least positive residue at 59 |
|---|---:|---:|---:|
| neither | 0 | 2 | 1171320396192254836391 |
| 80 only | 0 | 24 | 96163844172964233221 |
| 86 only (the observed support) | 0 | 15 | 141307670382109549181 |
| both | 0 | 86 | 65411994782884975781 |

The 127 phases are disjoint because every unselected port is forced composite. The least phase for the observed support is more than eleven times below the previously exhibited certificate's start residue. The conditional fraction of starts for this support is precisely 15/1785360769920000 on the wheel through 59. Under prime-tuple asymptotics for fixed linear forms, that is also the limiting fraction of marked-prime occurrences with these fixed wheel guards; the leading counts are the same across eligible residue classes because coefficients outside the wheel see an invertible change of variable. Under the same conjectural asymptotic the fraction of marked-prime occurrences with any extra prime in the fixed interval tends to zero (a finite union of one-extra-site tests). Thus forcing the holes with this wheel and simply finding a consecutive-prime occurrence are very different tests even conditionally.

## After the actual span 106

[Neményi's certificate](https://github.com/eliottcassidy2000/math/blob/15c4218032f321b151275cad5f56ed1b783d4004/research/gilbreath-actual-consecutive-span-106-optimum.md) attains the global minimum at one and two bits. For the [three span-116 tapes and unique span-132 tape](https://github.com/eliottcassidy2000/math/blob/3c6d7f8330dd22ab77e2d6b66594184073de29da/research/gilbreath-all-separations-minimizer-count-and-bridge-subdivision.md), the exact first preblocking wheels are **41,41,41 and 47**. Their counts at those first cutoffs are **63,6,6 and 283**. At the wider wheels 43,43,43 and 53 the counts are **5459,2458,1245 and 63102**.

I tested every wider-wheel phase up to final prime (10^{19}) at three bits and (10^{22}) at four. The candidates, survivors of the sieve through 997, and all-mark strong-base-2 passes were:

| target | starts in the specified phases | sieve survivors | all-mark passes |
|---|---:|---:|---:|
| 116, tape 1 | 4172671 | 3704 | 0 |
| 116, tape 2 | 1878805 | 1673 | 0 |
| 116, tape 3 | 951624 | 863 | 0 |
| 132 | 19362782 | 53120 | 0 |

A failed strong probable-prime test proves compositeness, so this is an exact negative for the specified phases and heights. It does not assert a positive primality certificate, rule out other phases whose holes need larger factors, or concern the prime-2 wall. At these heights the tested phases start beyond 997, so trial-sieve exclusion never removes a marked number equal to the sieve prime.

## Replay

For an uncovered site, split all assignments by the *first* allowed prime-residue choice that covers it, excluding the preceding choices in each branch; unlike a witness search, this makes the branches disjoint. An empty remainder contributes the product of domain sizes. The capacity bound is the sum of the independent per-prime maxima and can only overestimate coverage. CRT enumerates phases only at terminal leaves. For the height scan, sieve each progression in its progression index before applying the strong test.

```js
function count(limit,S=[0,1,3,25,31,39,43,45,46,48,54,76,84]){
const U=Array.from({length:Math.max(...S)+1},(_,i)=>i).filter(i=>!S.includes(i));
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67].filter(x=>x<=limit);
const bits=U.map((_,i)=>1n<<BigInt(i)),pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
const V=P.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>!S.some(x=>x%p===r))
 .map(r=>({r,m:U.reduce((m,x,i)=>m|(x%p===r?bits[i]:0n),0n)})));
const D=V.map(v=>(1n<<BigInt(v.length))-1n);
const I=U.map((h,i)=>V.flatMap((v,j)=>v.flatMap((x,k)=>x.m&bits[i]?[[j,k,1n<<BigInt(k)]]:[])));
let calls=0, leaves=0;const example=[];
function sample(D,i=0,n=1n,M=2n){if(i===P.length){example.push(n);return;}const p=BigInt(P[i]);for(let k=0;k<V[i].length;k++)if(D[i]>>BigInt(k)&1n){const r=(p-2n*BigInt(V[i][k].r)%p)%p;let t=0n;while((n+t*M)%p!==r)t++;sample(D,i+1,n+t*M,M*p);}}
function go(R,D){
 calls++;
 if(!R){leaves++;sample(D);return D.reduce((n,d)=>n*BigInt(pop(d)),1n);}
 if(D.some(d=>d===0n))return 0n;
 let cap=0;
 for(let j=0;j<P.length;j++){let t=0;for(let k=0;k<V[j].length;k++)if(D[j]>>BigInt(k)&1n)t=Math.max(t,pop(V[j][k].m&R));cap+=t;}
 if(cap<pop(R))return 0n;
 let w=null;
 for(let i=0;i<U.length;i++)if(R&bits[i]){
  const z=I[i].filter(([j,k,b])=>D[j]&b);
  if(!z.length)return 0n;
  if(!w||z.length<w.length)w=z;
  if(w.length===1)break;
 }
 w.sort(([j,k],[l,h])=>pop(V[l][h].m&R)-pop(V[j][k].m&R));
 let n=0n;
 const E=D.slice();
 for(const [j,k,b] of w){
  const F=E.slice();F[j]=b;
  n+=go(R&~V[j][k].m,F);
  E[j]&=~b;
  if(!E[j])break;
 }
 return n;
}
const n=go((1n<<BigInt(U.length))-1n,D);
return [limit,n.toString(),D.reduce((a,b)=>a*BigInt(pop(b)),1n).toString(),calls,leaves,example.sort((a,b)=>a<b?-1:a>b?1:0).map(String)];
}
function scan(P,M,phases,cap){
 const primes=[];for(let p=3;p<=997;p+=2)if(primes.every(j=>j*j>p||p%j))primes.push(p);
 const inv=(a,p)=>{let r=1;for(let i=0;i<p-2;i++)r=r*a%p;return r};
 const wheel=primes.filter(p=>M%BigInt(p)!==0n).map(p=>{let invm=inv(Number(M%BigInt(p)),p);return [p,BigInt(p),invm,P.map(d=>(p-d*invm%p)%p)]});
 const strong=n=>{let d=n-1n,s=0;while(!(d&1n)){d>>=1n;s++;}let x=1n,b=2n;for(let e=d;e;e>>=1n){if(e&1n)x=x*b%n;b=b*b%n;}if(x===1n||x===n-1n)return true;for(let j=1;j<s;j++){x=x*x%n;if(x===n-1n)return true;}return false;};
 const hit=[], raw=Array(P.length+1).fill(0);let candidates=0,survivors=0;
 for(const av of phases){const a=BigInt(av);if(a+BigInt(P.at(-1))>cap)continue;
 const L=Number((cap-BigInt(P.at(-1))-a)/M)+1,A=new Uint8Array(L);candidates+=L;
 for(const[p,b,inv,W]of wheel){const x=(p-Number(a%b)*inv%p)%p;for(const w of W)for(let j=(w+x)%p;j<L;j+=p)A[j]=1;}
 for(let j=0;j<L;j++)if(!A[j]){survivors++;const n=a+M*BigInt(j);let i=0;for(;i<P.length;i++)if(!strong(n+BigInt(P[i])))break;raw[i]++;if(i===P.length)hit.push(String(n));}
 }return {candidates,survivors,raw,hit};
}
const B=[0,1,3,25,31,39,45,46,48,54,76,84];
const masks=[[],[40],[43],[40,43]],s59=masks.map(m=>count(59,[...B,...m]));
if(s59.map(x=>x[1]).join()!=="2,24,15,86"||masks.some(m=>count(53,[...B,...m])[1]!=="0"))throw Error("168 phases");
if(s59[2][5][0]!=="141307670382109549181")throw Error("168 least phase");
const P=[[0,2,12,48,50,56,60,62,72,92,110,116],[0,6,18,48,50,56,60,66,78,92,110,116],[0,6,18,32,50,56,60,66,78,108,110,116],[0,2,6,18,62,66,68,72,116,128,132]],cut=[41,41,41,47],wide=[43,43,43,53], prev=[37,37,37,43];
const primes=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53];
const want=[[63,5459,4172671,3704],[6,2458,1878805,1673],[6,1245,951624,863],[283,63102,19362782,53120]];
for(let i=0;i<P.length;i++){
 const S=P[i].map(x=>x/2);if(count(prev[i],S)[1]!=="0")throw Error("cutoff");
 const a=count(cut[i],S),b=count(wide[i],S),M=primes.filter(p=>p<=wide[i]).reduce((a,p)=>a*BigInt(p),1n);
 const r=scan(P[i],M,b[5],i<3?10n**19n:10n**22n);
 if([Number(a[1]),Number(b[1]),r.candidates,r.survivors].join()!==want[i].join()||r.hit.length)throw Error(i);
}
```
