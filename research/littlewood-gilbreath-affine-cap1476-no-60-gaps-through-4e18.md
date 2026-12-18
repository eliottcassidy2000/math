# No 60-gap depth-six affine run below 4×10^18

The [62-gap exclusion](https://github.com/eliottcassidy2000/math/blob/e0b47475a8a4cc22318e565129a8f3b2911b1422/research/gilbreath-affine-cap1476-no-62-gaps-through-4e18.md) improves to **at most 59 consecutive gaps** for the marked affine family. Both drift signs are included and the final partial block is capped at each label's actual final occurrence. This is not a bound for nonaffine Gilbreath runs.

Write full gaps `g_j=u+(v−u)b_(j mod 8)+a floor(j/8)` with positive even `u<v`, nonzero even a, and odd XOR on each parity quartet of the eight mask bits. The [published exhaustive prime-gap table](https://sweet.ua.pt/tos/gaps.html) caps these gaps by 1476. For start >1000, the mod-3 and mod-5 tests used in the [72-gap replay](littlewood-gilbreath-affine-cap1476-no-72-gaps-through-4e18.md) force 30|a: with a unit drift their longest locally admissible prefixes are only 9 and 23 gaps. The signed search uses seven complete blocks to bound both base heights and |a|; then it checks both extremal blocks for each mask label. It does not reduce a partial block by reversal.

There are **76** locally admissible 60-gap shapes: 39 increasing and 37 decreasing. In the combined signed census the 7,11,13,17,19,23,29 screens leave 6454, 1174, 266, 160, 92, 82, 79 shapes respectively. Primes larger than 61 cannot distinguish an omission witness from complete coverage, since the shape has just 61 offsets.

I lifted every shape's shared start class via CRT through 47, then tested the actual integers up to `4·10^18−span`. All but one shape were gone by 241. For the tuple `(a,u,v,mask)=(-90,1308,1362,232)`, one start survives every prime through 257: **1,384,232,184,447,536,653**. Prime **263** divides its two prescribed endpoints at offsets **28,698** and **52,368**. The replay uses the full 60-gap offsets, not individual per-phase starts.

For A≤1000, sieve through 3000; this gives all 60 successors for each of 168 possible prime starts. For each 60-gap word extract the first block's two heights and the drift from the ninth gap, then check the exact format and parity mark. Zero words pass (the largest observed span is 452). This closes the low-start exception where an endpoint might equal a screening prime.

## Replay (JavaScript)

```js

function censusSigned(L,H=1476){
const masks=Array.from({length:256},(_,i)=>i).filter(m=>[85,170].every(a=>{let x=m&a,c=0;while(x){c++;x&=x-1;}return c%2;}));
function good(a,u,v,b,p,n=L){let s=0,M=1,full=(1<<p)-1;for(let j=0;j<n;j++){s=(s+(((b>>(j&7))&1)?v:u)+a*(j>>3))%p;if(s<0)s+=p;M|=1<<s;if(M===full)return false;}return true;}
const P=[3,5,7,11,13,17,19,23,29],banks=P.map(p=>{let B=new Uint8Array(p*p*p*256);for(let a=0;a<p;a++)for(let u=0;u<p;u++)for(let v=0;v<p;v++)for(let m of masks)B[(((a*p+u)*p+v)<<8)+m]=+good(a,u,v,m,p);return B;});
const ts=[],ph=[...Array(L+2).keys()].filter(p=>p>=31&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q));let c=Array(P.length).fill(0);
const nmin=Math.floor(L/8)-1,nlast=Math.floor((L-1)/8);const idx=masks.map(m=>{let ret=[0,0];for(let j=0;j<L;j++)ret[(m>>(j&7))&1]=j>>3;return ret;});for(let a=-30*Math.floor((H-2)/(30*nmin));a<=H/nmin;a+=30)if(a!==0)for(let v=Math.max(4,a<0?-a*nmin+4:4);v<=H-Math.max(0,a)*nmin;v+=2)for(let u=Math.max(2,a<0?-a*nmin+2:2);u<v;u+=2){let As=P.map(p=>(((((a%p+p)%p)*p+u%p)*p+v%p)<<8));for(let z=0;z<masks.length;z++){let m=masks[z],ij=idx[z];if(u+a*ij[0]<=0||v+a*ij[1]<=0||u+a*ij[0]>H||v+a*ij[1]>H)continue;let ok=1;for(let i=0;i<P.length;i++){if(!banks[i][As[i]+m]){ok=0;break;}c[i]++;}if(!ok)continue;for(let p of ph){let s=0;const S=new Set([0]);for(let j=0;j<L;j++){s=(s+(((m>>(j&7))&1)?v:u)+a*(j>>3))%p;S.add(s);if(S.size===p){ok=0;break;}}if(!ok)break;}if(ok)ts.push([a,u,v,m]);}}
return {ts,c};}


function lift(tup,L,rev=false,limit=4000000000000000000n){
const [a,u,v,b]=tup, E=[0];for(let i=0;i<L;i++)E.push(E.at(-1)+(((b>>(i&7))&1)?v:u)+a*(i>>3));const span=E.at(-1);if(rev)for(let i=0;i<E.length;i++)E[i]=span-E[i];
const ps=Array.from({length:1001},(_,p)=>p).filter(p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q)), mod=(x,p)=>(x%p+p)%p;
const test=ps.map(p=>{let A=new Uint8Array(p).fill(1);for(let x of E)A[mod(-x,p)]=0;return A;});
let M=1,R=[0];for(let i=0;ps[i]<=41;i++){let p=ps[i],inv=1;while((M%p)*inv%p!==1)inv++;let al=Array.from(test[i].keys()).filter(j=>test[i][j]),N=[];for(let x of R){const v=x%p;for(let y of al)N.push(x+M*mod((y-v)*inv,p));}R=N;M*=p;}
const i43=ps.indexOf(43),p43=43,p47=47;let inv43=1,inv47=1;while(M%43*inv43%43!==1)inv43++;while((M%47)*43*inv47%47!==1)inv47++;
const B=BigInt(M),B43=B*43n,B47=B43*47n,lim=limit-BigInt(span);
const A43=Array.from(test[i43].keys()).filter(j=>test[i43][j]),A47=Array.from(test[i43+1].keys()).filter(j=>test[i43+1][j]);
const q=[...ps.slice(i43+2)].map(BigInt),stats=Array(q.length).fill(0),Ps=ps.slice(i43+2);let S=[];
for(let r of R){const br=BigInt(r);for(let y of A43){let j=mod((y-r%43)*inv43,43);let v47=(r%47+M%47*j)%47;
for(let z of A47){let h=mod((z-v47)*inv47,47);let x=br+B43*BigInt(h)+B*BigInt(j);
for(;x<=lim;x+=B47){if(x<=1000n)continue;let k=0;for(;k<q.length;k++){if(!test[k+i43+2][Number(x%q[k])])break;stats[k]++;}if(k===q.length)S.push(x.toString());}
}}}
return {tup,rev,span,stats:stats.map((v,i)=>[Ps[i],v]).filter((x,i)=>((i===0||stats[i-1]>0)&&x[0]<=1000)),S};
}
const s=censusSigned(60);
if(s.ts.length!==76 || s.ts.filter(t=>t[0]>0).length!==39)throw Error("shape census");
let last=0;
for(const t of s.ts){
  const out=lift(t,60);
  if(out.S.length)throw Error(JSON.stringify(out));
  last=Math.max(last,out.stats.at(-1)[0]);
}
if(last!==263)throw Error(last);
```
