# Fixed Pell product square classes cannot synchronize the two original quarter-phase rails infinitely often

The [original-root Pell construction](https://github.com/eliottcassidy2000/abstract-structures/blob/486ac257769b0b6fa9b1ed22f48e64e34d547507/abstract-concepts/collatz-original-quarter-phase-fourteen-distinct-products-pell.md) gives fourteen distinct products infinitely often on each rail by forcing one exceptional product into a prescribed square class. **It cannot do this at infinitely many shared original parameters T using any fixed finite pool of square classes on each rail.** This holds even allowing either exceptional strip y=5546 or y=7611 and any permitted offset on each rail. It does not exclude synchronization with product square classes varying through an infinite set, or via a decoder using no price-four product.

## From two Pell reads to a genus-one constraint

Set v=6144T+1, ℓ=2124, k₊=2791, k₋=−895, so N_±=ℓv²+k_±v. The two [price-four strips](https://github.com/eliottcassidy2000/math/blob/ee80271fd780b89f1e8ca40100c80c09b9003b7d/research/collatz-quarter-phase-forced-product-strip-quota.md) have centers y=5546 and y=7611. For a genuine count of four, both hit scale pairs must flip: for each endpoint i with a_i dividing y the integer offset δ=4P−yN has to satisfy
```
        −(y/a_i)d_i ≤ δ < (y/a_i)(48−d_i).
```
Also δ≡−y j (mod 4) since N≡j (mod 6144). Thus the two strips on each rail have fixed finite offset menus, not menus that grow with T.

For any choices (y₊,δ₊),(y₋,δ₋) from those menus, the polynomials F_±(v)=y_±(ℓv²+k_±v)+δ_± are each separable. They never share a root: subtract the polynomials after dividing each by its leading y, so the only possible common root is v=(δ₋y₊−δ₊y₋)/(3686 y₊y₋). Substitute this fraction in the plus polynomial. The replay checks the resulting integer test for all 2,005,056 choices; it never vanishes.

There is also a short resultant-free check. Because all offsets satisfy |δ|/y<1/3, the alleged root satisfies |v|<1/5529. Its reduced denominator divides both ℓ gcd(y₊,y₋) (the rational-root theorem) and 3686 lcm(y₊,y₋) (the displayed root formula). For different strips their gcd is 708, so only v=0 fits, and neither congruence allows δ=0. For the same strip their gcd is 2y, so v=n/(2y) with |n|≤2. Substitution and multiplication by 4y shows y divides ℓ n². Since y/gcd(y,ℓ) is 47 or 43, this again forces n=0. Thus the paired quartics have four simple roots without depending on the exhaustive replay.

Now suppose each exceptional product is in a fixed positive integral square class G_±, so F_±(v)=4G_± z_±² with z_± integers. Then
```
        W² = G₊G₋ F₊(v) F₋(v),
        W = 4G₊G₋ z₊z₋.
```
The right-hand side is a squarefree quartic (four simple geometric roots), so the smooth affine curve has genus one. [Siegel's integral-point theorem, genus-one case](https://doi.org/10.1017/S0305004100045904), gives only finitely many integer pairs (v,W). Take the finite union over the two offset menus and any fixed finite pools of G. In particular the original seed's two Pell families may both work at T=1, but cannot share infinitely many T. The proof does not count the common parameters or say they are exhausted by the seed.

```js
const A=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n];
const yList=[5546n,7611n],mod=(v,p)=>(v%p+p)%p;
const ell=2124n, rails=[];
for(const [r,j] of [[297n,4915n],[1227n,1229n]]){
 const k=j-ell,d=A.map(a=>mod(a*j-4n*r,6144n));
 rails.push(yList.map(y=>{
  const I=A.map((a,i)=>y%a===0n?i:-1).filter(i=>i>=0);
  const lo=I.map(i=>-y/A[i]*d[i]).reduce((a,b)=>a>b?a:b);
  const hi=I.map(i=>y/A[i]*(48n-d[i])).reduce((a,b)=>a<b?a:b)-1n;
  const offsets=[];for(let e=lo;e<=hi;e++)if(mod(e+y*j,4n)===0n){
   if(y*y*k*k-4n*ell*y*e<=0n)throw Error("repeated root");
   offsets.push(e);
  }
  return {y,k,offsets};
 }));
}
let checks=0;
for(const p of rails[0])for(const q of rails[1]){
 const H=(p.k-q.k)*p.y*q.y;
 for(const d of p.offsets)for(const e of q.offsets){
  const n=e*p.y-d*q.y;
  if(p.y*(ell*n*n+p.k*n*H)+d*H*H===0n)throw Error("shared root");
  checks++;
 }
}
if(checks!==2005056)throw Error(checks);
```
