# No synchronized sevenfold ray in small multiple-return crossing gaps

**FINITE-EXACT** for the stated shell bounds. This tests a construction, not the unrestricted Chan–Pak spectrum.

The [crossing-matchings formula](erdos-chan-pak-gap-growth-is-crossing-matching.md) encodes the full count for positive gap size g as Σ_(j=1)^5 c_j j^g when each shore has at most four vertices. We swept every such ordered shell with at most seven reversed arcs crossing the gap and matching number at least two. There are **13,071 distinct profiles**. None has an exact sevenfold relation with another profile, even after shifting one gap size by any fixed integer.

The proof of exhaustiveness has no cutoff on growing gap length or relative shift:
* Swapping shore sizes costs nothing because reversing the total order and taking the converse interchanges them and preserves full counts.
* For any fixed integer shift the vectors must agree coefficientwise after scaling: the functions j^g for distinct positive j are linearly independent, and restricting to large integers g still detects the largest surviving base. Comparing the leading terms first forces the same base on both sides.
* Across this census leading coefficients run from 2 to 774 and bases are at least 3. A putative shift s must satisfy 3^|s| ≤ 7·774/2 < 3^8. Thus comparing both directions for shifts 0–7 tests all exact rays.

Moreover, any fixed pair and shift can agree at **at most four positive gap lengths**, even when the sizes are arbitrarily large. A nonzero sum of r distinct positive-base exponentials has at most r−1 real roots: divide by its lowest exponential and apply Rolle's theorem inductively. Here r≤5.

The obstruction is to a *fixed* pair of profiles, not isolated primes. With both templates free at each common gap size g=1,2,…,6, the exact counts of primes p for which both p and 7p occur were **63, 175, 184, 79, 26, 5**. For example at g=3 one profile gives 173 and another gives 1211. In zero-based row-major crossing masks, the smaller shell is 2×3 with mask 13 and weights (−7,9,4); the larger is 3×3 with mask 275 and weights (−7,3,30,6). The profiles have different top bases, so this relation is not a ray.

This complements the [positive one-tail constructions](https://github.com/eliottcassidy2000/abstract-structures/blob/876106d56c6b22e5ea118345e4052472e8608ead/abstract-concepts/chan-pak-common-tail-equal-reversal-sevenfold-rays.md). Their matching number is one and they are outside this census. The next structural route is to loosen the requirement that every reversed arc crosses the same gap while retaining a small number of exponential modes.

Node replay:

```js
function h(n, flips){
 const N=1<<n,d=new Int32Array(N*n),A=new Int32Array(n);
 for(let i=0;i<n;i++)A[i]=(N-1)^((1<<(i+1))-1);
 for(const [i,j] of flips){A[i]^=1<<j;A[j]^=1<<i;}
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let s=1;s<N;s++)for(let z=s;z;z&=z-1){
  const i=31-Math.clz32(z&-z),f=d[s*n+i];
  if(f) for(let v=A[i]&~s;v;v&=v-1){const b=v&-v,j=31-Math.clz32(b);d[(s|b)*n+j]+=f;}
 }
 return d.slice((N-1)*n).reduce((a,b)=>a+b);
}
function poly(a,b,mask){
 const E=[];for(let i=0;i<a;i++)for(let j=0;j<b;j++)if(mask>>(i*b+j)&1)E.push([i,j]);
 const C=Array(Math.min(a,b)+2).fill(0),L=[],R=[];
 function match(ml,mr){
  const k=L.length;
  const last=Array(k+1).fill(-1),first=Array(k+1).fill(b);
  for(let i=0;i<k;i++){last[i+1]=L[i];first[i]=R[i];}
  function alloc(x){
   if(x===a+b){
    let r=0;for(let t=0;t<=k;t++)if(last[t]>=0&&first[t]<b&&(mask>>(last[t]*b+first[t])&1))r++;
    let z=1;for(let i=0;i<=r;i++){C[k+1-i]+=i%2?-z:z;z=z*(r-i)/(i+1);}
    return;
   }
   if(x<a){
    if(ml>>x&1){alloc(x+1);return;}
    for(let t=0;t<=k;t++)if(!t||L[t-1]<x){const z=last[t];last[t]=Math.max(z,x);alloc(x+1);last[t]=z;}
   }else{
    const y=x-a;if(mr>>y&1){alloc(x+1);return;}
    for(let t=0;t<=k;t++)if(t===k||y<R[t]){const z=first[t];first[t]=Math.min(z,y);alloc(x+1);first[t]=z;}
   }
  }
  alloc(0);
  for(const [l,r] of E)if(!(ml>>l&1)&&!(mr>>r&1)){L.push(l);R.push(r);match(ml|1<<l,mr|1<<r);L.pop();R.pop();}
 }
 match(0,0);
 return C;
}
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const val=(c,g)=>c.reduce((x,y,k)=>x+y*k**g,0);

const M=new Map();
for(let a=1;a<=4;a++)for(let b=a;b<=4;b++)for(let mask=1;mask<1<<(a*b);mask++){
 if(pop(mask)>7)continue;
 const c=poly(a,b,mask);if(c.slice(3).every(x=>x===0))continue;
 if(a+b<=6&&val(c,2)!==h(a+b+2,Array.from({length:a*b},(_,i)=>i).filter(i=>mask>>i&1).map(i=>[Math.floor(i/b),a+2+i%b])))throw Error('subset DP');
 const k=c.slice(1);while(k.at(-1)===0)k.pop(); M.set(String(k),k);
}
if(M.size!==13071)throw Error("profile census");
const lead=[...M.values()].map(x=>x.at(-1));
if(Math.max(...lead)!==774||Math.min(...lead)!==2)throw Error("shift bound");
for(const k of M.values())for(let s=0;s<=7;s++){
 if(M.has(String(k.map((r,j)=>r*7*(j+1)**s))))throw Error("lower shifted");
 if(s&&M.has(String(k.map((r,j)=>r*7/(j+1)**s))))throw Error("upper shifted");
}
const prime=p=>{if(p<2)return false;for(let k=2;k*k<=p;k++)if(p%k===0)return false;return true;};
const counts=[];
for(let g=1;g<=6;g++){const I=new Set([...M.values()].map(k=>k.reduce((a,y,j)=>a+y*(j+1)**g,0)));
 counts.push([...I].filter(x=>I.has(7*x)&&prime(x)).length);
}
if(String(counts)!=="63,175,184,79,26,5")throw Error("isolated pairs");

```
