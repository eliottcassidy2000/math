# Full-ending Pascal seams: exact small-wheel divisor and stronger finite exclusions

In the [two-local-hit model with a full third block](https://github.com/eliottcassidy2000/math/blob/a8a359d3cfc66b7f2e75660fb701ad157b3a0b64/research/gilbreath-two-local-hits-full-ending-primorial-quotient.md), let the two full gaps be mP,nP with n>2m, width b=2k, and P the prime product through b+1. The first block alternates C+K,C. All small wheels (p≤b+1) are cleared **exactly** by the ternary unit condition and the following divisor of K. Its logarithm is asymptotic to **393b/560**. Using it with a direct hole test, the full-ending cap is **strictly above 50,000P** at widths **1024, 2048 and 4096**. These are lower bounds, not claimed optima.

## Why the full-ending scale has a different mod-nine inventory

Both full blocks are stationary mod p≤b+1. At any p>3 in this range, either K≡0 and all gaps vanish, or C≡−5K and division by the alternating return −9K reveals two arcs of addresses, [0,k] and [r,r+k−1] modulo p, with r=4/9 mod p. If p≤k+1 the first arc is already the whole field. Otherwise they fill iff p−k≤r≤k+1. In integers r=(ℓp+4)/9, where ℓ is determined by p mod 9:

| p mod 9 | 1 | 2 | 4 | 5 | 7 | 8 |
|:---|---:|---:|---:|---:|---:|---:|
| ℓ | 5 | 7 | 8 | 1 | 2 | 4 |

In a filling wheel K must vanish; in a nonfilling one there is no restriction. Thus D is 2 times the product of the odd p≠3 passing this cutoff, and exactly D|K is imposed by the nonternary small wheels. At 3, K,C must be units with K≡C. The leading cutoff in each class is 9k/max(ℓ,9−ℓ). By the [prime number theorem in progressions](https://academic.oup.com/qjmath/article/75/4/1505/7920892), the sum of their logarithmic weights is asymptotic to
```
          (9b/6)(1/5+1/7+1/8) = (393/560)b.
```
This differs from the [four-fifths law for the letter-13 alternating ending](https://github.com/eliottcassidy2000/math/blob/2d7bc845fd72400c5c1be799491fc916258c7e7f/research/gilbreath-two-hit-letter13-exact-mod9-scale-cutoff.md), where a nonstationary third block supplies two more progressions.

## Finite exclusion and replay

The existing coordinates for a full ending still apply with Q replaced by D: write the third letter as 5+3v, put B=P/(3D), and take K=D·(n−m)B/v. Integrality and the mod-3 unit check reduce to v/gcd(v,B) dividing n−m and matching 3-adic valuations. The two strict local hits and positive filler give n>2m and 5(n−m)<3mv<8(n−m).

For larger p first check the common-hole test on the two full blocks, using a short list of eligible residues for m/n at the first few primes. For a surviving m,n,v, divide every address by P mod p and use the seam of the two full blocks as origin. With t=K/P, the first block’s return is A=2m−9t, its odd-side offset X=m−4t, and its end-to-seam displacement is Z=kA+bm. Thus a candidate common hole z is spoiled by the first block iff z+Z belongs to A·[0,k] or X+A·[0,k−1]. This is an exact modular membership test even when A=0. It needs no full tape walk and does not conflate independent starts with a shared origin.

The code reproduces the known 128 and 512 exact winners, and rejects every candidate through 50,000 at each of the next three widths. No consecutive-prime realization is asserted.

```js
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const mod=(x,p)=>(x%p+p)%p;
const gcd=(a,b)=>b?gcd(b,a%b):a;
function force(b,p){
 if(p===2)return true;if(p===3)return false;
 if(p<=b/2+1)return true;
 const k=b/2,l={1:5,2:7,4:8,5:1,7:2,8:4}[p%9],r=(l*p+4)/9;
 return p-k<=r&&r<=k+1;
}
function solve(b,lim){
 const k=b/2,ps=Array.from({length:3*b},(_,i)=>i+2).filter(prime);
 let P=1n,D=1n;
 for(let p of ps){if(p>b+1)break;P*=BigInt(p);if(force(b,p))D*=BigInt(p);}
 const B=P/(3n*D), rs=ps.filter(p=>p>b+1).map(p=>{
   const q=BigInt(p), inv=new Int32Array(p);inv[1]=1;for(let i=2;i<p;i++)inv[i]=mod(-Math.floor(p/i)*inv[p%i],p);
   return {p,q,inv,h:p-b-1,Jinv:inv[Number(P%q)],rev:null};
 });
 for(let row of rs.slice(0,6)){let {p,h,inv}=row;row.rev=new Set;for(let x=1;x<=h;x++)for(let y=1;y<=h;y++)row.rev.add(mod(-y*inv[x],p));}
 const p0=rs[0].p, ratios=[...rs[0].rev].sort((a,b)=>a-b);
 const vr=new Int32Array(3*lim+1),v3=new Int8Array(3*lim+1);
 for(let v=1;v<vr.length;v++){vr[v]=v/gcd(v,Number(B%BigInt(v)));if(v%3===0)v3[v]=v3[v/3]+1;}
 function legal(m,n,v){
  let T=null;
  for(let {p,q,inv,h,Jinv} of rs){
   let f=m%p,g=n%p;if(!f&&!g)continue;
   let K;
   if(v%p)K=mod((n-m)*inv[(3*v)%p],p);
   else {if(T===null)T=D*(BigInt(n-m)*B/BigInt(v));K=mod(Number(T%q)*Jinv,p);}
   const A=mod(2*f-9*K,p), X=mod(f-4*K,p),Z=mod(k*A+b*f,p),ia=inv[A];
   const ok=z=>{
     let even=mod(z+Z,p),odd=mod(even-X,p);
     if(A)return mod(even*ia,p)>k&&mod(odd*ia,p)>=k;
     return even!==0&&odd!==0;
   };
   let yes=false;
   if(f){for(let x=1;x<=h;x++){let z=(x*f)%p;if(g&&mod(-z*inv[g],p)>h)continue;if(!g&&z===0)continue;if(ok(z)){yes=true;break;}}}
   else for(let y=1;y<=h;y++){let z=mod(-y*g,p);if(z&&ok(z)){yes=true;break;}}
   if(!yes)return false;
  }
  return true;
 }
 let attempts=0,hit=0;
 for(let n=3;n<=lim;n++){
  let list=[];
  if(n%p0===0){for(let m=1;2*m<n;m++)list.push(m);}
  else {
   const r=[0,...ratios.map(a=>a*(n%p0)%p0)];
   for(let m of r)for(m=m||p0;2*m<n;m+=p0)list.push(m);
  }
  let wins=[];
  outer:for(let m of list){
   for(let {p,rev,inv} of rs.slice(1,6))
    if(m%p&&n%p&&!rev.has((m%p)*inv[n%p]%p))continue outer;
   let d=n-m;
   for(let v=Math.floor(5*d/(3*m))+1;3*m*v<8*d;v++){
    if(d%vr[v]||v3[d]!==v3[v])continue;
    attempts++;
    if(legal(m,n,v))wins.push([m,5+3*v]);
   }
  }
  if(wins.length)return {b,n,wins,attempts,D:String(D)};
 }
 return {b,none:lim,attempts};
}
for(let [b,lim,want,M] of [[128,400,393,114],[512,520,514,442],
 [1024,50000,0,31966],[2048,50000,0,20578],[4096,50000,0,6891]]){
 const r=solve(b,lim);
 if((r.n??0)!==want||r.attempts!==M)throw Error("scan "+b);
}
```
