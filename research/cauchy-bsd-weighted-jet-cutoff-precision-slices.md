# Weighted ordinary BSD cutoff: exact single-digit width and the deep precision slices

For `(p^u+g)^k` on `(Z/p^D)[g]/g^(L+1)`, write D=u(A-1)+d, 1<=d<=u. The termwise cutoff is A+L. A saving s means vanishing at K=A+L-s, with 1<=s<=L. The coefficient at j requires
```
v_p(binomial(K,j)) >= u(j-L+s-1)+d.
```
Only j>L-s require positive debt. This is an ordinary-jet result, not a claim that the mixed-family maps admit this description.

**Single nonzero width digit.** If L=m p^a with 1<=m<p, a saving s occurs exactly when [A,A+L-s] contains a multiple of p^(a+u(s-1)+d). As A runs uniformly modulo this modulus, the exact tail probability is (L-s+1)/p^(a+u(s-1)+d). In particular every extra saved power costs u additional high digits, rather than one, but the first saving is priced by d rather than u.

Proof: the top j=L coefficient pays its factorial floors exactly through level a, so needs a multiple M at level a+u(s-1)+d in the last L factors. If K<L the surviving coefficient at j=K is a unit and the asserted interval has no such multiple. Otherwise the multiple is unique, because L<p^(a+1). If M<A then j=K-M>L-s has zero binomial valuation: all factors M+i, 1<=i<=j, have the same valuation as i, since j<L<p^(a+1). This forbids saving. Conversely if M>=A, every demanded j-window contains M, the lower floor differences are nonnegative, and the one high multiple covers the top debt and therefore all debts. For u=d=1 this is [Euler's one-digit law](https://github.com/eliottcassidy2000/math/blob/2c7d7efdc5521bcec9d2cb47559d21fdd175eaf1/research/euler-bsd-single-digit-width-jet-cutoff.md).

**Arbitrary width in deep precision slices.** Let B=p^h be the smallest p-power greater than L; write K=BH+r. Suppose d>h (hence u>h). Let b_r(L) count borrows when subtracting L from the h low digits r, including the exiting borrow. The exact test for saving s is
```
r <= L-s and v_p(H) >= u(s-1)+d-b_r(L).
```
Use v_p(0)=infinity. The uniform precision tail over A, with d fixed, is exactly
```
p^(-u(s-1)-d)/B * sum_{r=0}^{L-s} p^b_r(L).
```
Indeed, if L-s<r<=L, j=r has zero valuation. If r>L, j=L borrows only within the low h digits and cannot meet d. Otherwise all demanded coefficients borrow into H, whose additional valuation is common. Their low borrow counts differ by at most h, while debt increases by u>h at each step. Thus the top coefficient uniquely determines the debt. The cutoff also gives the correct forced-zero answer for K<L. Averaging the geometric valuation of H gives the tail. The factor multiplying p^(-u) from one tail to the next is at most one, since the low residue sum is truncated at the next site. Unlike the one-digit width case, weights in the truncated sum need not be constant.

This uses the low/high split in [the concurrent all-width two-register law for u=1](https://github.com/eliottcassidy2000/math/blob/f61889b33beb673a8cd72dfc60579f0ad6fa275e/research/bsd-ordinary-jet-two-register-precision-law.md); the new point is the weighted precision phase and the one-coefficient collapse at arbitrary width when d>h. The marked-staircase atlas card suggests preserving both the low address and its survival weight. Three archive draws: [July's integer-floor proof of a lonely-density bound](https://github.com/eliottcassidy2000/math/commit/85d19c146ac09f0fde3547503e68a62ee50bd7bb) tests the effects of floor cancellation; [November's rooted tournament residue closure](https://github.com/eliottcassidy2000/math/commit/a5c1f3d775c3d8b00bc4821286258326a6f33510) distinguishes coarse residue coverage from the marked pair state; [October's unit-circle Petersen reduction](https://github.com/eliottcassidy2000/math/commit/b75f4939293794c04521a88a0dd4b620621f034a) warns that preserving a named configuration is stronger than matching a reduced count. [Littlewood's rotating prime cuts](https://github.com/eliottcassidy2000/math/blob/1c8c53cb29b9ca0c65efa35700b39ee0e2352e4c/research/littlewood-gilbreath-five-unit-first-blocker-rotating-cuts.md) likewise need the names of the cuts. Neither transfer supplies prime adjacency or the Gilbreath wall.

Replay: 634,298 comparisons for the weighted one-digit result and 1,574,823 for the arbitrary-width deep slices; overlap is counted in both totals. Integral valuations, no approximate binomial coefficients.
```js
const floor=Math.floor;
const vp=(n,p)=>{let v=0;while(n%p===0){n/=p;v++}return v};
function brute(p,u,L,s,A,d){const K=A+L-s;let v=0;for(let j=1;j<=Math.min(K,L);j++){v+=vp(K-j+1,p)-vp(j,p);if(v<u*(j-L+s-1)+d)return false;}return true;}
let n=0,m=0;
for(const p of [2,3,5,7,11])for(let L=1;L<=32;L++){
 let B=1,h=0;while(B<=L){B*=p;h++}
 const a=h-1,scale=B/p,uni=L%scale===0;
 for(let s=1;s<=L;s++)for(const u of [1,2,h+1,h+3])for(const d of [...new Set([1,u])]){
  if(!uni&&d<=h)continue;
  const ex=a+u*(s-1)+d;
  for(const start of new Set([1,B+1,B*p*p+1,Math.max(1,p**Math.min(ex,12)-L),p**Math.min(ex,12)+1]))for(let A=start;A<start+B;A++){
    const K=A+L-s,r=K%B,H=(K-r)/B;
    const truth=brute(p,u,L,s,A,d);
    if(uni){const mod=p**ex;if((floor(K/mod)>floor((A-1)/mod))!==truth)throw Error([p,L,s,u,d,A,"one"]);n++}
    if(d>h){
      let carry=0; for(let z=p;z<=B;z*=p)carry+=floor(r/z)-floor((r-L)/z)-floor(L/z);
      const pred=r<=L-s&&(H===0||vp(H,p)>=u*(s-1)+d-carry);
      if(pred!==truth)throw Error([p,L,s,u,d,A,"all"]);m++;
    }
  }
 }
}
console.log({n,m});
```
