# Two missing CRT marks control the Mondrian second-order frontier

Apply the [periodic rounding law](https://github.com/eliottcassidy2000/each-problem/blob/999da98bb8fc033e518b2161a5c19b115dd61196/mondrian/prescribed-valuation-aspect-frontier-exact-rounding-law.md) to the [odd-prime valuation frontier](https://github.com/eliottcassidy2000/math/blob/c71f801393e95fa5b5159aebfa684389c6b42862/research/mondrian-marked-prime-relative-aspect-counterexample.md). Keep v_p(a)=1 and v_p(b)=0 for p>24. All the following concerns the least-gap d=1 lines after they take over the relative-aspect optimum.

## Two deletions, rather than a fresh sieve

Start with the weaker mark p|a. The two signed d=1 families have k in two named residue classes modulo p. Their short-side marks form an alternating circular word with gaps g,h>0 and g+h=184800p. (Distinctness follows because opposite signs cannot give the same short side: a coincidence with d=1 would force both adjacent integers near a common short side to be multiples of 672 and 275 in opposite roles, which implies 672 and 275 both divide the short side, and then neither divides its successor.) In the larger period L=184800p² there are p copies of each signed residue. Exact valuation deletes one mark of each sign, those for which p²|a.

If these deletions are not adjacent in the pre-deletion circular list, each removes one g and one h and substitutes one g+h. The final multiset is g^(p−2), h^(p−2), (g+h)^2 where the superscripts indicate multiplicities. If they are adjacent, three consecutive gaps are replaced by one; the multiset is either g^(p−2), h^(p−1), (2g+h)^1 or its g,h reflection. There is no other possibility. Consequently the specialized 2-adic-free frontier has only these two kinds of local period defects, even though the density alone cannot recognize either one.

For p>275 the two deletions cannot be adjacent: their horizontal multipliers are different multiples of p² modulo 275p². The marked short side differs from 672a by either 0 or 1, hence their cyclic distance is at least 672p²−1>184800p. Here the horizontal multipliers cannot coincide because the two signed equations would give 275|2.

## Exact p=29

The weaker gaps are 3,332,449 and 2,026,751. The missing positions in the larger period 155,416,800 are 63,297,024 and 92,119,775. They are not adjacent. The final gap multiset has **27** copies of each weaker gap and **two** gaps of 5,359,200. Thus the maximum eventual short-side rounding loss has supremum 5,359,200, and its limiting mean is

    [27*(3332449² + 2026751²)+2*5359200²] / (2*155416800)
    ≈ 1,506,244.24137948.

The limiting mean is over the moving area-budget's square-root coordinate as in the rounding law, not over selected tilings. The exact maximum period gap is about twice the mean arc length; equal spacing with the same density would miss this.

```js
const K=184800,p=29,L=K*p*p;
const a=[];
for(let k=0;k<p*p;k++)for(const [x0,y0] of [[133,325],[142,347]]){
  const x=x0+275*k,y=y0+672*k;
  if(x%p===0)a.push([Math.min(672*x,275*y),x%(p*p)===0]);
}
a.sort((x,y)=>x[0]-y[0]);
const w=a.filter(x=>!x[1]).map(x=>x[0]), h={};
for(let i=0;i<w.length;i++){
  const d=(w[(i+1)%w.length]-w[i]+L)%L;
  h[d]=(h[d]||0)+1;
}
if(w.length!==56 || h[2026751]!==27 || h[3332449]!==27 ||
   h[5359200]!==2 || a.filter(x=>x[1]).map(x=>x[0]).join()!=="63297024,92119775")
  throw Error("rounding mismatch");
```
