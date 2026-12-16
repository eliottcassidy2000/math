# A fourth Pell relay: 37643 reads the first 3137 digit

2026-12-16. Continue the [3137 relay](https://github.com/eliottcassidy2000/math/blob/b88a414cf31404ab6503efc4d18482fac82a852a/research/collatz-pell-3137-relays-first-live-523-digit.md) on the actual length-32 two-join Pell conic. Given the coarse 3137 cell and the branch, **37643 is the least good prime that reads the first 3137 lift digit**. On the nested zero cell B≡11 mod 3137, zero first lift (B≡11 mod 3137²) corresponds to B≡14582 mod 37643 on both branches.

Write U=5+2√6 and Z_e=(6+√6)U^e=X_e+Y_e√6 of norm 30. As before B is a fixed affine function of X_e², with unit slope at these primes. Coarse branch means e≡1 or 4 mod 6. The coarse 3137 address fixes e=e0+3138j. The return U^3138=(1,1786·3137) mod 3137² and unit XY on the coarse board imply that the first lift digit is an affine function of j mod 3137 with nonzero slope.

A relay modulo a good prime P needs 3137 to divide the order of U modulo P; otherwise e can be changed by a period of the relay, within the fixed coarse and original guard cell, without fixing the lift digit. The norm-one group order must be P−1 or P+1. The only smaller prime candidates are 12547 and 25097. At the former the quadratic algebra splits and the group order is 12546; at the latter it does not split and the order is 25098. At P=37643 the actual unit order is 6274=2·3137. Thus U^3138 generates its subgroup H of order 3137.

## The reflection test

For an odd-order H acting on a nonzero-norm seed v in a quadratic field of odd characteristic, two orbit points have the same squared X-coordinate only if they agree up to sign or conjugation. The sign alone cannot identify distinct elements of the same vH. Reflection, with either sign, can cause a collision only if ±bar(v)/v lies in H. In particular if H has prime order q and (bar(v)/v)^q is neither +1 nor −1, there are no folds. The same criterion for a specified cyclic H holds for the negative direction too: if the reflected coset overlaps, conjugation acts as j↦j0−j on the exponent ring, pairing all but one of its odd-numbered addresses. This prices precisely the lost square mark, not a new legality condition on the two paths.

Here for v=(6+√6)U^a, at a=1 and at a=4 the power (bar(v)/v)^3137 is the same pair (18822,25195) mod 37643, so reflection never identifies two addresses. Any actual coarse-phase representative on the same branch yields the same coset, as e0≡a mod 6 and gcd(6,6274)=2. The two branches have the same B addresses, since negation is U^3137 and changes parity. The zero refinements have (e0,j)=(1267,1672) and (2836,103). The four coarse anchors 41, 523, 3137, 37643 have independent active exponent periods 7,29,523,3137, giving 333052153 anchor cells. Adding the earlier decoded fine digits still supplies no free choices.

The next candidate relay for 37643 must first have unit order divisible by 37643 and then pass a reflection test. The new anchor is itself regular: U^6274=(1,1220084916) mod 37643² and the second coordinate has valuation one. This is finite local structure of the existing Collatz witness, not a new global tie between the primes or a descent result.

## Exact replay

```js
const md=(a,m)=>(a%m+m)%m;
const m=(a,b,p)=>[md(a[0]*b[0]+6n*a[1]*b[1],p),md(a[0]*b[1]+a[1]*b[0],p)];
function power(a,n,p){let r=[1n,0n];for(;n;n>>=1n,a=m(a,a,p))if(n&1n)r=m(r,a,p);return r;}
const U=[5n,2n],Z=[6n,1n],q=3137n,P=37643n;
const u=(e,p)=>power(U,e,p), num=(x,n,p)=>power([x,0n],n,p)[0];
function isp(p){for(let d=2n;d*d<=p;d++)if(p%d===0n)return false;return p>1n;}
const lower=[];for(let p=3n;p<P;p+=2n)if(((p-1n)%q===0n||(p+1n)%q===0n)&&isp(p))lower.push(p);
if(lower.join()!=="12547,25097"||num(6n,6273n,12547n)!==1n||num(6n,12548n,25097n)!==25096n||!isp(P))throw Error("minimal");
if(u(2n*q,P).join()!=="1,0"||u(q,P).join()!=="37642,0"||u(2n,P).join()==="1,0")throw Error("order");
if(u(3138n,q*q).join()!=="1,5602682"||u(2n*q,P*P).join()!=="1,1220084916")throw Error("lift");
const read=(e,p,phi)=>{const x=m(Z,u(e,p),p)[0];return md((92064214136n+2n*3n**18n*x*x)*num(14755320499n,phi-1n,p),p);};
for(const [a,e,j] of [[1n,1267n,1672n],[4n,2836n,103n]]){
 let v=m(Z,u(a,P),P);v=[v[0],md(-v[1],P)];
 const ratio=m(m(v,v,P),[num(30n,P-2n,P),0n],P);
 if(power(ratio,q,P).join()!=="18822,25195")throw Error("reflection");
 if(e%6n!==a||read(e,q,q-1n)!==11n||read(e+3138n*j,q*q,q*q-q)!==11n||read(e+3138n*j,P,P-1n)!==14582n)throw Error("zero digit");
}
```
