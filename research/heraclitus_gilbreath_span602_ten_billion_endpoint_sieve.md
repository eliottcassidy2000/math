# The span-602 Gilbreath packet through ten billion: 212 endpoint hits, none consecutive

The [shortest wheel-admissible strict minimum-sign cubic template](https://github.com/eliottcassidy2000/math/blob/761ea9f592e66b7026d161bcea90e03e8bd85b69/research/gilbreath-three-sign-cubic-packet-sharp-prime-wheel-span.md) has endpoint offsets H=(0,8,18,32,56,98,176,330,602). Test this and its reflection 602−H. The earlier endpoint bound 10^8 gave 14 and 8 all-prime endpoint matches, with at least 24 undesignated primes in every match. Counting only packets whose last endpoint is at most the named bound, the extended census is:

| endpoint ceiling | H | reflected H |
| --- | ---: | ---: |
| 10^8 | 14 | 8 |
| 10^9 | 37 | 32 |
| 10^10 | 108 | 104 |

Through 10^10 the written orientation has unique minimum **16** undesignated primes, when the start is **2,787,657,251**; the reflection has unique minimum **13**, at **2,785,866,257**. The reflected endpoint list, expressed as offsets of that start, is
`0,272,426,504,546,570,584,594,602`.
The extra primes are at offsets
`32,42,66,102,140,146,186,206,254,264,366,474,494`.
Thus even the cleanest hit contains 22 primes, not the nine required for consecutivity. This rules out just these two exact templates through this finite cutoff, not other three-sign tapes. It complements the [full unwanted-interior CRT cover](https://github.com/eliottcassidy2000/math/blob/6334b5dc0da6dc773412ef78be43d0182f9de8c6/research/gilbreath-three-sign-cubic-prime-wheel-full-cover.md): that isolates possible endpoint primes in one progression, whereas this scan takes all starts in a numerical range and keeps actual interior primality.

## Exact replay and independent local check

The primorial through 19 is 9,699,690. There are 18,144 allowed residues in either orientation. Each orientation first enumerates all allowed residues in each complete or truncated period. Residue tests from 23 through 251 remove any start having an endpoint divisible by the tested prime. Every start at most 251 is checked separately so an endpoint equal to its own sieve prime is not lost. A surviving endpoint or undesignated odd position is verified by trial division with every prime up to its square root. The code uses only exact integers below 2^53. The count of starts above 251 surviving the through-19 wheel is 18,705,749 and 18,705,747 respectively, and after the through-251 tests it is 123,179 and 123,757. A separate interval sieve can check the lists at the two minimizing starts without repeating the whole scan.

```js
const B=10_000_000_000, Z=[0,8,18,32,56,98,176,330,602];
const U=Math.floor(Math.sqrt(B))+1, A=new Uint8Array(U+1), P=[];
for(let p=2;p<=U;p++)if(!A[p]){P.push(p);for(let x=p*p;x<=U;x+=p)A[x]=1;}
function prime(v){if(v<2)return false;for(const p of P){if(p*p>v)return true;if(v%p===0)return v===p;}return true}
function run(H){
 let wheel=[0], W=1; const F=[];
 for(const p of P){
  if(p>251)break;
  const V=new Uint8Array(p);for(const q of H)V[(p-q%p)%p]=1;
  if(p<=19){const u=[];for(let j=0;j<p;j++)for(const r of wheel)if(!V[(j*W+r)%p])u.push(j*W+r);wheel=u;W*=p;}
  else F.push([p,V]);
 }
 let hits=0, early=0, mid=0, min=999, best, all=[], tiers=[0,0];
 function hit(s){if(!H.every(h=>prime(s+h)))return;hits++;if(s+602<=1e8)early++;if(s+602<=1e9)mid++;
  let cnt=0,extra=[];for(let j=2;j<602;j+=2)if(!H.includes(j)&&prime(s+j)){cnt++;extra.push(j)}
  if(cnt<min){min=cnt;best=[s,s+602,extra];} if(cnt<=17)all.push([s,cnt]);
 }
 for(let s=3;s<=251;s+=2)hit(s);
 for(let x=0;x<=B;x+=W)outer:for(const r of wheel){
   const s=x+r;if(s<=251||s+602>B)continue;tiers[0]++;
   for(const [p,V] of F)if(V[s%p])continue outer;
   tiers[1]++;hit(s);
 }
 return {W,classes:wheel.length,tiers,hits,early,mid,min,best,all};
}
const out=[run(Z),run(Z.map(x=>602-x).reverse())];if(out[0].early!==14||out[1].early!==8)throw Error("baseline");
if(JSON.stringify(out.map(a=>[a.hits,a.mid,a.min,a.best[0]]))!==
  "[[108,37,16,2787657251],[104,32,13,2785866257]]")throw Error("extended scan");
function localSeg(start,H){
 const banned=new Uint8Array(603);
 for(const p of P){if(p*p>start+602)break;for(let j=(p-start%p)%p;j<=602;j+=p)banned[j]=1;}
 if(H.some(i=>banned[i]))throw Error("local endpoint");
 return Array.from({length:603},(_,i)=>i).filter(i=>!banned[i]&&!H.includes(i));
}
[out[0],out[1]].forEach((a,i)=>{
 const H=i?Z.map(x=>602-x).reverse():Z;
 if(String(localSeg(a.best[0],H))!==String(a.best[2]))throw Error("local auxiliary sieve");
});
console.log(out);
```
