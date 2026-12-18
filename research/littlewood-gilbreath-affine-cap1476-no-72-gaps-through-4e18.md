# No 72-gap depth-six affine run below 4×10^18

This strengthens the [80-gap exclusion](https://github.com/eliottcassidy2000/math/blob/2f9ad6146acc9b4921400bfbab04612b19b3b3d6/research/hardy-gilbreath-affine-cap1476-no-80-gaps-through-4e18.md) and the [76-gap exclusion](https://github.com/eliottcassidy2000/abstract-structures/blob/8cf486feb5c2caf321d1d5228495921e0c3ef5ad/abstract-concepts/gilbreath-affine-cap1476-no-76-gaps-through-4e18.md) to **at most 71 actual consecutive gaps** under the same height ceiling. It excludes both drift signs for the marked affine family only.

Use full even gaps `g_j = u+(v−u)b_(j mod 8)+a floor(j/8)`, with 0<u<v even, a nonzero even, and the eight mask bits having odd XOR on both parity quartets. The [exhaustive prime-gap table](https://sweet.ua.pt/tos/gaps.html#computationalresults) gives a cap of 1476 when both prime endpoints are below 4×10^18. For starts above 220, any offset wheel must omit a residue modulo each screened prime. If p=3 or 5 does not divide a, invert the drift modulo p. Looping over u,v in F_p and all 64 masks then gives at most 9 or 23 gaps respectively before the offsets fill the wheel (reproduced separately). Thus 30 divides a.

There are nine full blocks in 72 gaps, so reversal exactly swaps the signs: reverse the mask bits and translate both base heights by 8a. A cap on all 72 gaps gives `v+8a≤1476` on the positive orientation. The positive census leaves 2726, 501, 70, 38, 18, 11, 9 shapes after the successive wheels 7,11,13,17,19,23,29, and eight after all primes up to the endpoint count (larger primes cannot be covered).

For each of the eight, CRT-lift its positive offset set and its reflection through the span. All starts above 220 are gone by prime 149:

| positive tuple (a,u,v,mask) | span | forward first empty wheel | reversed first empty wheel |
|---|---:|---:|---:|
| 30, 78, 522, 232 | 30240 | 107 | 109 |
| 30, 24, 756, 23 | 36720 | 101 | 107 |
| 30, 408, 852, 232 | 54000 | 107 | 97 |
| 30, 12, 918, 232 | 42120 | 149 | 149 |
| 30, 42, 948, 232 | 44280 | 137 | 109 |
| 30, 252, 1158, 232 | 59400 | 127 | 113 |
| 60, 18, 402, 232 | 32400 | 109 | 113 |
| 60, 492, 918, 232 | 68040 | 127 | 107 |

For either drift sign the minimum theoretical span of nine full positive-even blocks with nonzero even drift is at least `8(2+4+…+18)=720`. Direct sieving through 700 gives the 72nd successor of 211 (the largest prime ≤220) as 653, so any consecutive run starting at or below 220 fails the span requirement. Above that cutoff the result excludes even the prescribed all-prime endpoints, given the physical cap; it does not just exclude consecutive arrangements.

## Replay (JavaScript)

The CRT combines terms exactly as Numbers through 41 (modulus 304250263527210), then uses BigInt for the 43 and 47 lifts and all height tests. The one big extra lift produces all relevant starts below the stated ceiling, before subsequent screens. Offsets for the reverse run are span minus the original offsets. This avoids assumptions about consecutive primes beyond invoking the verified cap and dealing with the small starts.

```js

function census(L,H=1476){
const masks=Array.from({length:256},(_,i)=>i).filter(m=>[85,170].every(a=>{let x=m&a,c=0;while(x){c++;x&=x-1;}return c%2;}));
function good(a,u,v,b,p,n=L){let s=0,M=1,full=(1<<p)-1;for(let j=0;j<n;j++){s=(s+(((b>>(j&7))&1)?v:u)+a*(j>>3))%p;if(s<0)s+=p;M|=1<<s;if(M===full)return false;}return true;}
const P=[3,5,7,11,13,17,19,23,29],banks=P.map(p=>{let B=new Uint8Array(p*p*p*256);for(let a=0;a<p;a++)for(let u=0;u<p;u++)for(let v=0;v<p;v++)for(let m of masks)B[(((a*p+u)*p+v)<<8)+m]=+good(a,u,v,m,p);return B;});
const ts=[],ph=[...Array(L+2).keys()].filter(p=>p>=31&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q));let c=Array(P.length).fill(0);
for(let a=30;a<=H/Math.floor((L-1)/8);a+=30)for(let v=4;v<=H-a*Math.floor((L-1)/8);v+=2)for(let u=2;u<v;u+=2){let As=P.map(p=>(((a%p*p+u%p)*p+v%p)<<8));for(let m of masks){let ok=1;for(let i=0;i<P.length;i++){if(!banks[i][As[i]+m]){ok=0;break;}c[i]++;}if(!ok)continue;for(let p of ph){let s=0;const S=new Set([0]);for(let j=0;j<L;j++){s=(s+(((m>>(j&7))&1)?v:u)+a*(j>>3))%p;S.add(s);if(S.size===p){ok=0;break;}}if(!ok)break;}if(ok)ts.push([a,u,v,m]);}}
return {ts,c};}


function lift(tup,L,rev=false,limit=4000000000000000000n){
const [a,u,v,b]=tup, E=[0];for(let i=0;i<L;i++)E.push(E.at(-1)+(((b>>(i&7))&1)?v:u)+a*(i>>3));const span=E.at(-1);if(rev)for(let i=0;i<E.length;i++)E[i]=span-E[i];
const ps=Array.from({length:220},(_,p)=>p).filter(p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q)), mod=(x,p)=>(x%p+p)%p;
const test=ps.map(p=>{let A=new Uint8Array(p).fill(1);for(let x of E)A[mod(-x,p)]=0;return A;});
let M=1,R=[0];for(let i=0;ps[i]<=41;i++){let p=ps[i],inv=1;while((M%p)*inv%p!==1)inv++;let al=Array.from(test[i].keys()).filter(j=>test[i][j]),N=[];for(let x of R){const v=x%p;for(let y of al)N.push(x+M*mod((y-v)*inv,p));}R=N;M*=p;}
const i43=ps.indexOf(43),p43=43,p47=47;let inv43=1,inv47=1;while(M%43*inv43%43!==1)inv43++;while((M%47)*43*inv47%47!==1)inv47++;
const B=BigInt(M),B43=B*43n,B47=B43*47n,lim=limit-BigInt(span);
const A43=Array.from(test[i43].keys()).filter(j=>test[i43][j]),A47=Array.from(test[i43+1].keys()).filter(j=>test[i43+1][j]);
const q=[...ps.slice(i43+2)].map(BigInt),stats=Array(q.length).fill(0),Ps=ps.slice(i43+2);let S=[];
for(let r of R)for(let y of A43){let j=mod((y-r%43)*inv43,43);let v47=(r%47+M%47*j)%47;
for(let z of A47){let h=mod((z-v47)*inv47,47);let x=BigInt(r)+B43*BigInt(h)+B*BigInt(j);
for(;x<=lim;x+=B47){if(x<=220n)continue;let k=0;for(;k<q.length;k++){if(!test[k+i43+2][Number(x%q[k])])break;stats[k]++;}if(k===q.length)S.push(x.toString());}
}}
return {tup,rev,span,stats:stats.map((v,i)=>[Ps[i],v]).filter((x,i)=>((i===0||stats[i-1]>0)&&x[0]<=199)),S};
}
const shapes=census(72).ts;
if(shapes.length!==8)throw Error(shapes);
const final=[];
for(const t of shapes)for(const reverse of [false,true]){
  const r=lift(t,72,reverse);
  if(r.S.length)throw Error(JSON.stringify(r));
  final.push(r.stats.at(-1)[0]);
}
if(String(final)!=="107,109,101,107,107,97,149,149,137,109,127,113,109,113,127,107")throw Error(final);
```
