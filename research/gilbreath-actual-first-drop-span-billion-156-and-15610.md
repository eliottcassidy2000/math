# Actual prime first-drop pairs: 156 and 15,610 through one billion

This extends the [100-million actual census](https://github.com/eliottcassidy2000/math/blob/021896c80cca6ccf10a8ad18c333d1244458c576/research/weil-gilbreath-actual-first-drop-pairs-minimum-through-100-million.md), not the distinct [shortest admissible tape scan](https://github.com/eliottcassidy2000/math/blob/119dd4c7b93ddc49cc48adb2cb60aea78a7d07ac/research/gilbreath-minimal-span-tapes-prime-realization-through-ten-billion.md).

Through final prime 10^9 the unrestricted-separation minima are 156 for precisions 1–3, 168 for precision 4, and 15,610 for precision 5. No precision >=6 pair of span **less than one million** occurs in this range. No exclusion at larger span is claimed.

| Precision | Windows (starts) | Half-gap rows | First drops (depth; positive value) | Full span |
|---|---|---|---|---:|
| 1–3 | 155646703, 155646793 | (2,6,15,7,3), (2,6,7,15,3) | (3;4), (2;3) | 156 |
| 4 | 69074561, 69074651 | (1,2,22,6,8), (1,2,6,22,8) | (3;15), (4;1) | 168 |
| 5 | 521980861, 521996359 | (5,10,38,1,2), (5,10,6,33,2) | (3;14), (2;1) | 15610 |

Separate trial division across the full three supporting intervals returns 12, 13 and 767 primes. In particular the new narrow record has an unsubdivided bridge (155646769,155646793), while the five-bit receipt contains **755 intermediate primes**. The latter is a useful example where collapsing is legitimate for a span objective and grossly inaccurate for a tape census. Trial division verified each of the six marked six-prime windows. This neither proves Gilbreath nor settles the global minimum for prime pairs.

### Replay and completeness within the stated window

The five half-gaps are (a,b,c,d,e). The comparison key stores a,b,e, full width, and all remaining 2-adic valuations not fixed by these coordinates. In particular it does not identify zero with any positive valuation: four-bit slots reserve 15 for zero, and all the positive half-gaps and differences in every compared window are below 311005/2 in principle. In this sieve the following stronger independent check is available: the largest actual consecutive gap is below 512 (insert an assertion at the consecutive-prime update). Thus no positive valuation is 15. Different first-drop depths are required. The sum equality and common endpoints imply that a congruence on c is exactly the top-row congruence. At precision >=5 a nonzero transfer has absolute size >=32, so each row must have at least one of c,d >=33. In a bucket an older start with the same c and first-drop depth is dominated by the nearer start. Expiry deletes nothing within the declared span caps. The existing 50-million results merely provide initial strict upper bounds at precisions 1–5: all bounds are beaten by the replay. At precision >=6 the cap stays strict and finite.

```js
function scan(N){
const p=[];for(let d=3;d*d<=N;d+=2){let ok=true;for(let k=3;k*k<=d;k+=2)if(d%k===0){ok=false;break;}if(ok)p.push(d);}
const L=1<<20,B=new Uint8Array(L/2);
const lo=new Map,hi=new Map, best=[2809,2809,2809,3463,311005,1000000,1000000,1000000], rec=best.map(()=>null);
const v=x=>x?(31-Math.clz32(x&-x)):15;
let a0=0,a1=0,a2=0,a3=0,a4=0,a5=0;
for(let l=0;l<N;l+=L){B.fill(0);const e=Math.min(l+L,N);for(let d of p){if(d*d>e)break;let t=Math.max(d*d,Math.ceil((l+1)/d)*d);if(t%2===0)t+=d;for(let j=(t-l-1)/2;j<B.length;j+=d)B[j]=1;}
for(let i=0;i<B.length;i++){if(B[i])continue;const z=l+2*i+1;if(z<3||z>N)continue;a0=a1;a1=a2;a2=a3;a3=a4;a4=a5;a5=z;if(a4&&a5-a4>=512)throw Error('gap slot');if(!a0)continue;
let a=(a1-a0)/2,b=(a2-a1)/2;if(b<2*a)continue;
const c=(a3-a2)/2,d=(a4-a3)/2,e=(z-a4)/2;
const f=b-a,g=Math.abs(b-c),h=Math.abs(d-c),j=Math.abs(e-d);
const k=Math.abs(g-f),m=Math.abs(h-g),n=Math.abs(j-h),o=Math.abs(m-k),r=Math.abs(n-m),s=Math.abs(r-o);
const drop=k<f?(k?2:0):o<k?(o?3:0):s<o?(s?4:0):0;if(!drop)continue;
const w=z-a0;
const key=[a,b,e,w,v(c)+16*v(d)+256*v(g)+4096*v(h)+65536*v(j)+1048576*v(k)+16777216*v(m)+268435456*v(n),v(o)+16*v(r)+256*v(s)].join("/");
function visit(M,K,span,mask,cut){let arr=M.get(K);
const now={x:a0,z,c,drop,g:[a,b,c,d,e]};
if(arr) {let ix=0;for(const u of arr){if(z-u.x<=span)arr[ix++]=u;else continue;if(u.drop===drop||u.c===c||((u.c-c)&mask))continue;
const bit=v(Math.abs(u.c-c));for(let t=cut;t<Math.min(bit,cut?8:4);t++)if(z-u.x<best[t]){best[t]=z-u.x;rec[t]=[u,now];}}
arr.length=ix;const old=arr.findIndex(u=>u.c===c&&u.drop===drop);if(old>=0)arr.splice(old,1);arr.push(now);
}else M.set(K,[now]);}
if(w<Math.max(...best.slice(0,4)))visit(lo,key,3463,1,0);
if(Math.max(c,d)>=33)visit(hi,key+":"+(c&31),1000000,31,4);
}
if(l%104857600===0){for(const [M,cut] of [[lo,3463],[hi,1000000]])for(const [k,o] of M)if(o.at(-1).x<l-cut)M.delete(k);}
}
return {best,rec};}
console.log(JSON.stringify(scan(1000000000)));
```
