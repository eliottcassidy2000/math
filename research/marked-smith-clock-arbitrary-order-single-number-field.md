# Any prescribed Taylor digit can first distinguish two Smith clocks of the same number-field mark

[Euler's cubic witness](https://github.com/eliottcassidy2000/math/blob/5830ae470d693f3e81c0bae6e00235601d5ca18b/research/marked-smith-clock-third-order-cubic-phase.md) shows that the same rational mark and the entire first/second-moment power clock miss an actual scalar comparison. For every integer m≥2, there are two orders in **one number field**, carrying the **same primitive integral element**, with equal Smith-clock moments through m−1 at every power and first difference at m off the exact period-three phases. The orders are identical locally away from the named prime. This applies to the [matrix two-leg Smith comparison from the December 14 paper](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L215-L271), not by itself to the particular g₀ operator in [Project 11's named quotient](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/126eed284ccdbe3e7d7ef0791abbd16f1843a9e2/Edition/P/Elimination/Q/QuotientMonomialBasisAndDeterminantBounds.lean#L223-L308).

Cauchy independently gives the [arbitrary-order cubic-block split](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f66893b3c93a866a1f1178cef5160d9f56c83b72/sources/marked-smith-clock-arbitrary-first-visible-order.md). The distinguishing result here descends those blocks to one field. Littlewood's [recentered orders](https://github.com/eliottcassidy2000/math/blob/4de59a0f6945a7a8c8a09ffed9f79ef41029f0be/research/marked-smith-power-clock-recentered-orders.md) give a different, stronger failure of unshifted power probes: identical full clocks need not determine the underlying order, while shifts can recover further data.

## Integral blocks and a finite-difference split

Take a prime p≡1 mod 3 and an integer B≥2m. In the split local algebra E=Q_p[x]/(x³−p^(3B)), use the weight profile (B−2i,B+i,B+i), for each i between 0 and m. For nondecreasing nonnegative weights w₁,w₂,w₃ summing to 3B the basis (1,x/p^w₁,x²/p^(w₁+w₂)) defines an order. In fact writing the last two elements e₁,e₂, the products are e₁²=p^(w₂−w₁)e₂, e₂²=p^(w₃−w₂)e₁, and e₁e₂=p^(w₃−w₁). Multiplication by x cyclically rotates the basis with these weights. Thus for k=3q+r, the offsets from kB are zero at r=0, i(−2,1,1) at r=1, and i(2,−1,−1) at r=2, as exact Smith multisets.

Let c_i=(−1)^(m−i) binom(m,i). In the first product order take c_i copies of profile i when c_i>0 and in the second take −c_i copies when c_i<0. Each product has M=2^(m−1) factors, so they are embedded in the same E^M with the same mark (x,…,x). For any degree d, the difference in unnormalized d-th moments is the d-th moment of the base offset profile times Σ c_i i^d. The latter sum vanishes for d<m and equals m! at d=m by the ordinary forward-difference formula. Since (−2)^m+2 is nonzero for m≥2, the first difference is at m. The normalized difference at k≡1 is m![(−2)^m+2]/(3M); at k≡2 it is multiplied by (−1)^m. Thus Euler's sign exchange is an odd-order phenomenon: an even-order defect has the *same* leading sign in the two nonzero phases.

The Taylor version follows by writing Δ=log(N/Σ exp(−λ e_j)) and taking λ=τ/k, with N=3M. Common lower moments cancel also after taking the logarithm. Off the zero phases the first different Taylor coefficient, in t=τ log(p)/k, is (−1)^(m+1) times the normalized m-th moment difference divided by m!. All powers divisible by three agree as full spectra, not just to finite order.

## Descent to one number field with a primitive mark

The direct product is not essential. First separate the factors by replacing x in copy ℓ by x+p^Hℓ, choosing H>3B. This is multiplication by x times the unit 1+p^Hℓ/x in *both* local orders: 1/x=x²/p^(3B), and the correction lies in p times either order. Its every power therefore has exactly the old Smith data. The 3M p-adic coordinates of the new mark are all distinct: the three original roots p^Bζ have different residues after division by p^B, and distinct shifts separate copies of each root.

Choose a monic polynomial over Z approximating the product of the 3M linear factors with these p-adic roots to arbitrarily high p-adic coefficient precision, and Eisenstein at a second prime. The integer coefficients exist by CRT. Hensel lifting at the distinct old roots matches all of the new roots separately, arbitrarily closely as the prescribed coefficient precision increases. This follows from the simple-root Hensel inequality even though some of the old pairwise differences are nonunits: their finitely many fixed derivative valuations can be exceeded. The Eisenstein polynomial defines one degree-3M number field K with primitive integral mark α and with K⊗Q_p identified with the marked product of completions. Make the approximation close enough that α divided by the old shifted mark has coordinates in 1+p times each local order; such a neighborhood exists because both orders are full p-adic lattices and the mark is invertible. This again preserves the *entire* power clock, not just a bounded prefix.

Finally impose either local order at p and the common maximal order elsewhere. Concretely, choose c so that both local orders contain p^c times the maximal local order and take their preimages under O_K→O_K/p^c O_K. This gives two integral orders containing the same α, with the prescribed completions and with no discrepancy at any other finite prime. The rational multiplication operator and hence its archimedean spectrum coincide as well. We make no claim that the two lattices carry the same chosen Euclidean metric.

## Exact replay of the block calculation
```js
const assert=x=>{if(!x)throw Error("moment or integral weight")};
const C=(n,k)=>{let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v};
const check=(m,k)=>{
 const B=2*m,N=3n*2n**BigInt(m-1),a=Array(m+1).fill(0n),b=a.slice();
 for(let i=0;i<=m;i++){
  const w=[B-2*i,B+i,B+i],f=(m-i)%2?b:a;
  assert(w[0]>=0&&w[0]<=w[1]&&w[1]<=w[2]);
  const r=k%3;
  for(let s=0;s<3;s++){
   let e=(k-r)*B;for(let j=0;j<r;j++)e+=w[(j+s)%3];
   for(let j=0;j<=m;j++)f[j]+=C(m,i)*BigInt(e-k*B)**BigInt(j);
  }
 }
 assert(a[0]===N&&b[0]===N);
 for(let j=0;j<m;j++)assert(a[j]===b[j]);
 let fac=1n;for(let i=2;i<=m;i++)fac*=BigInt(i);
 const want=k%3===0?0n:((k%3===1?-2n:2n)**BigInt(m)+2n*(k%3===1?1n:-1n)**BigInt(m))*fac;
 assert(a[m]-b[m]===want);
};
for(let m=2;m<=14;m++)for(let k=0;k<=39;k++)check(m,k);
console.log("520 exact moments-and-weights comparisons");
```

This is a lower limit on compressing comparison data for arbitrary marked orders. It is not a claim about which moments the released Lean proof actually needs, nor about an absolute comparison over Spec Z.
