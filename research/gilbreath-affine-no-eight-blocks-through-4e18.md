# No eight full blocks of a consecutive-prime depth-six affine tape below 4×10^18

This lowers [Neményi's 65-gap ceiling](https://github.com/eliottcassidy2000/math/blob/9580fb33b64394c1b36fc82692a2ee3d1e176337/research/gilbreath-affine-cap1476-no-66-gaps-through-4e18.md) to **63 gaps**. Both endpoints must be below the stated height. Both drift signs are included. This is a finite exclusion for the marked affine family, not a claim that 63 is attained or that arbitrary Gilbreath runs are bounded this way.

Write the gap at j as u+(v−u)b_(j mod 8)+a floor(j/8), with positive even u<v, nonzero even a, and each of the two parity quartets of b of odd weight. The [exhaustive prime-gap data](https://sweet.ua.pt/tos/gaps.html#computationalresults) cap the physical gaps at 1476 in this range. On a 64-gap word, both heights appear in every block. The mod-3 and mod-5 coverage ceilings with nonzero drift in those fields are 9 and 23 respectively (small exact replay below), so 30 divides a when the starting prime exceeds 211.

The census leaves **42** local shapes: **21 increasing and 21 decreasing**. The same start must survive every prime residue test. Lifting the wheel residues to a common starting integer removes all 42; no veto prime larger than 197 is needed in this order. All surviving local shapes have span at least 25,920. For starts at most 211 a direct sieve gives maximum 64-consecutive-gap span 402; even without the shape census the first eight full blocks span at least 8(2+4+…+16)=576. This separately covers primes which can equal a wheel prime, including the prime 2.

The replay keeps the large starting height as a BigInt and never reduces a rounded start. Initial CRT classes have modulus M≤2^53−1. Write each candidate as s+Mj and enumerate the j residues required by the next wheel. Testing s+Mj modulo later primes uses only small exact integers, with a guard. The j upper bound includes a few starts past the terminal cap, harmless for an exclusion. Counts after the last veto are identically zero even before trimming that superset.

```js
function primeList(H){const a=[];for(let p=2;p<=H;p++)if(a.every(q=>q*q>p||p%q))a.push(p);return a}
const mask=Array.from({length:256},(_,i)=>i).filter(m=>[85,170].every(a=>{let x=m&a,c=0;while(x){c++;x&=x-1;}return c%2;}));
function mod(x,p){return (x%p+p)%p}
function disallow(L,a,u,v,b,p){
  let z=0;
  if(p<31){let M=1,F=(1<<p)-1;for(let j=0;j<L;j++){z=mod(z+((b>>(j&7)&1)?v:u)+a*(j>>3),p);M|=1<<z;if(M===F)return true;}return false;}
  const S=new Uint8Array(p);S[0]=1;let free=p-1;
  for(let j=0;j<L;j++){z=mod(z+((b>>(j&7)&1)?v:u)+a*(j>>3),p);if(!S[z]){S[z]=1;if(!--free)return true;}}
  return false;
}
function census(L,H=1476){
 const A=primeList(L+1).filter(p=>p>2),P=A.filter(p=>p<=19),rest=A.filter(p=>p>19), t=(L-1)>>3, q=L&7;
 const bank=P.map(p=>{const ar=new Uint8Array(p**3*256);for(let a=0;a<p;a++)for(let u=0;u<p;u++)for(let v=0;v<p;v++)for(let b of mask)ar[((a*p+u)*p+v)*256+b]=+disallow(L,a,u,v,b,p);return ar});
 const out=[];
 for(let d=30;d*(t-1)<H;d+=30)for(let sg of [1,-1]){
  const a=d*sg,lo=2+Math.max(0,(-a)*(t-1)),hi=H-Math.max(0,a*(t-1));
  for(let v=lo+2;v<=hi;v+=2)for(let u=lo;u<v;u+=2){
   const idx=P.map(p=>((mod(a,p)*p+u%p)*p+v%p)*256);
   const upper=(1<<(q||8))-1;
   const validLow=u+a*t>=2&&u+a*t<=H,validHigh=v+a*t>=2&&v+a*t<=H;
   for(let b of mask){
    if((b&upper)&&!validHigh || (b&upper)!==upper&&!validLow)continue;
    let ok=true;for(let i=0;i<P.length;i++)if(bank[i][idx[i]+b]){ok=false;break}
    if(ok)for(let p of rest)if(disallow(L,a,u,v,b,p)){ok=false;break}
    if(ok)out.push([a,u,v,b]);
   }
  }
 }
 return out;
}
function inv(x,p){for(let u=1;u<p;u++)if(x*u%p===1)return u;throw Error("bad inverse")}
function lift(t,L){
 const [a,u,v,b]=t,E=[0];for(let i=0;i<L;i++)E.push(E.at(-1)+((b>>(i&7)&1)?v:u)+a*(i>>3));
 const limit=4000000000000000000n-BigInt(E.at(-1));
 const rows=primeList(211).map(p=>{
   const A=new Uint8Array(p).fill(1);for(const e of E)A[mod(-e,p)]=0;
   const R=[...A.keys()].filter(x=>A[x]);return {p,A,R};
 }).sort((a,b)=>a.R.length*b.p-b.R.length*a.p||a.p-b.p);
 let M=1,S=[0],k=0;
 while(k<rows.length&&M*rows[k].p<=Number.MAX_SAFE_INTEGER){
  const {p,R}=rows[k++],n=[],v=inv(M%p,p);
  for(const s of S)for(const r of R)n.push(s+M*mod((r-s%p)*v,p));
  M*=p;S=n;
 }
 const {p,R}=rows[k],M0=BigInt(M),v0=inv(M%p,p),n=Number(limit/M0);
 if(!Number.isSafeInteger(212*n+211))throw Error('unsafe quotient');
 const rhs=rows.slice(k+1).map(({p,A})=>({p,A,mp:M%p}));
 const ctr=Array(rhs.length).fill(0),keep=[];
 for(const s of S){const r0=s%p, rj=rhs.map(x=>s%x.p);
   for(const r of R)for(let j=mod((r-r0)*v0,p);j<=n;j+=p){
    let i=0;for(;i<rhs.length;i++){const {p,A,mp}=rhs[i];if(!A[(rj[i]+mp*j)%p])break;ctr[i]++;}
    if(i===rhs.length){const x=BigInt(s)+M0*BigInt(j);if(x>211n&&x<=limit)keep.push(x.toString());}
   }
 }
 const death=ctr.indexOf(0);
 return {t,span:E.at(-1),seed:S.length,veto:death<0?null:rhs[death].p,keep};
}
for (const [p,expected] of [[3,9],[5,23]]) {
 let L=0;
 for(let a=1;a<p;a++)for(let u=0;u<p;u++)for(let v=0;v<p;v++)for(const b of mask){
   let j=1;while(j<=64&&!disallow(j,a,u,v,b,p))j++;L=Math.max(L,j-1);
 }
 if(L!==expected)throw Error("local drift "+p);
}
const ans=census(64).map(t=>lift(t,64));
if(ans.length!==42||ans.some(x=>x.keep.length||x.veto===null)||Math.max(...ans.map(x=>x.veto))!==197)throw Error(JSON.stringify(ans));
const small=primeList(1000);
if(Math.max(...small.flatMap((p,i)=>p<=211?[small[i+64]-p]:[]))!==402)throw Error("small starts");
console.log(ans);
```

## Follow-up: the exact upper bound improves to 60

Running the same sign-aware census at length 61 leaves 74 locally admissible shapes, and two concrete starts after the wheel through 211. Both have composite prescribed endpoints:

| drift, low, high, mask | start | endpoint offset | divisor |
| --- | ---: | ---: | ---: |
| −30,252,1158,23 | 2077962123125406703 | 32196 | 241 |
| −90,1308,1362,232 | 1384232184447536653 | 28698 | 263 |

For small starts at most 211, the largest 61-gap span is 388, while seven complete blocks alone span at least 448. Neither candidate is represented as a genuine run. The ceiling is now **60** for the same marked family, not an attainment claim.

Append this to the replay above:
```js
const lower=census(61).map(t=>lift(t,61));
const last=lower.flatMap(r=>r.keep.map(s=>({t:r.t,s})));
if(lower.length!==74||JSON.stringify(last)!=='[{"t":[-30,252,1158,23],"s":"2077962123125406703"},{"t":[-90,1308,1362,232],"s":"1384232184447536653"}]')throw Error(JSON.stringify(last));
for(const [i,e,p] of [[0,32196,241],[1,28698,263]]) {
 const [a,u,v,b]=last[i].t,E=[0];
 for(let j=0;j<61;j++)E.push(E.at(-1)+((b>>(j&7)&1)?v:u)+a*(j>>3));
 const endpoint=BigInt(last[i].s)+BigInt(e);
 if(!E.includes(e)||endpoint<=BigInt(p)||endpoint%BigInt(p))throw Error("last veto");
}
if(Math.max(...small.flatMap((p,i)=>p<=211?[small[i+61]-p]:[]))!==388)throw Error("small starts 61");
```
