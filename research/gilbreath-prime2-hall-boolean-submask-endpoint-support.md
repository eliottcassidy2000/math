# A common low filter turns the 37-style endpoint split into one Boolean mask

The [two-sided Hall test](https://github.com/eliottcassidy2000/math/blob/635339df1f919af69c2e202321e895950e9df606/research/gilbreath-prime2-high-low-hall-rank-test.md) uses initial and terminal **intervals** of low Newton indices. Those intervals can greatly overstate the support. A single invertible filter, shared by every endpoint, reveals the exact joint low support away from two common boundary slots.

For an endpoint with degree d=Pj+r and low origin c in [0,P−1], its exceptional parts, taken together, are supported after the filter on exactly
```
{ (r−k) mod P : k is a binary submask of c } minus {P−2,P−1},
```
before any zero high factors or inter-endpoint cancellations. The portion that does not wrap belongs to the first high label; the wrapped portion belongs to the second. Thus each endpoint's low support has at most 2^popcount(c) places, irrespective of how long its old Hall intervals were. A prospective first failure must match at least **3,931** high labels to low places in this sharpened graph; if one keeps the two exact boundary entries, it must match **3,933**.

## Exact low Newton coefficients

Use Q(z)=1+z+z² and A_d(x)=[z^d](1+z)^x/Q(z), zero for negative d. By [low carry pricing](https://github.com/eliottcassidy2000/math/blob/5374f014ddfdc011af898afc291cb170dc0b41cf/research/gilbreath-prime2-ternary-endpoint-low-carry-pricing.md) the two exceptional columns in physical low coordinate v are A_r(v+c) and, for v≥V=P−c+r+2, A_(v−V)(v+c−P). Reciprocity A_d(x)=A_d(d+1−x) rewrites the latter as A_(v−V)(−r−1).

Newton-transform both columns (the coefficient at u is Δ^u at v=0). The first becomes p(u)=A_(r−u)(c). The second has ordinary series z^V(1+z)^(−r−1)/Q(z) in the physical coordinate. The binary Pascal transform of an ordinary series F(z) is (1+z)^(−1) F(z/(1+z)); this follows coefficientwise. Also Q(z/(1+z))=Q(z)/(1+z)^2. Hence the Newton series of the second is z^V(1+z)^(c−P)/Q(z). For 0≤u<P its coefficient is q(u)=A_(u−V)(c), since for indices below P, Lucas makes the source exponent periodic mod P. This is an exact pair of reflected impulse responses in the *same* low-Newton coordinate.

## One filter, two directions

On the cyclic width-P low vector, let E be forward shift and apply Q(E)=1+E+E². This is invertible: over F₂, E^P−1=(E+1)^P is coprime to Q(E). For u≤P−3 it gives
```
Q(E)p(u) = binom(c,r−u) mod 2,
Q(E)q(u) = binom(c,u+2−V) mod 2.
```
The first follows by acting against the prefix and the second by the reciprocal action shifted twice. The wrap errors affect only the final two slots. If retaining them, the first has respectively b(c,r−P+2)+A_r(c) and b(c,r−P+1)+A_r(c)+A_(r−1)(c); the second has A_(P−2−V)(c)+A_(P−1−V)(c) and A_(P−1−V)(c). Here b(c,k)=binom(c,k) mod 2, with negative k interpreted as zero.

In the nonwrapped part use k=r−u≤r. In the wrapped part put k'=c−(u+2−V). The condition that u+2−V is a submask of c equals that k' is a submask of c, since complementing within the bits of c creates no binary borrow. Now u=P+r−k' with k'>r. Both parts therefore use the same one-way circular list r−k. Removing the last two slots removes any difference between this description and the linear endpoints. In particular a low mask c=0 contributes only one low slot apart from the two shared boundary slots, even when the old interval graph assigned it thousands.

The invertible low filters do not enlarge the global ternary remainder. Dropping the two low boundary columns can lose at most two rank, so of the 3,935 needed free-cluster rank at least 3,931 must be paid by the sparse exceptional graph after allowing the two common remainder directions. Keep high-label normalization and degree projection as in the preceding Hall test; if several endpoints use the same high label, their **actual low vectors add by XOR** before taking support. Matching still only upper-bounds rank, so this gives a stronger veto, not a sufficient test for a route to exist.

## Small exhaustive check

```js
const b=(x,k)=>k<0?0:Number((BigInt(x)&BigInt(k))===BigInt(k));
function A(c,r){let x=0;for(let j=0;j<=r;j++)if((r-j)%3!==2)x^=b(c,j);return x}
for(let P of [4,8,16,32,64])for(let c=0;c<P;c++)for(let r=0;r<P;r++){
 let V=P-c+r+2;
 for(let u=0;u<P-2;u++){
  let x=0,y=0;
  for(let k=0;k<3;k++){x^=A(c,r-u-k);y^=A(c,u+k-V);}
  if(x!==b(c,r-u)||y!==b(c,u+2-V)||
     (x|y)!==b(c,(r-u+P)%P))throw Error([P,c,r,u]);
 }
}
```

Archive transfers: [the four-vertex XOR record](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) motivates one common basis rather than unrelated left and right summaries; [the named residue-tree atlas](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) keeps the actual carry; and [the Ferrers guarded allocation](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) reflects exactly the no-borrow complement on the submask of c. The missing arithmetic step remains to rule out enough paired addresses in any hypothetical larger-parent route on the true prime prefix.
