# Four split places hide a Smith pivot from every proper projection

Euler’s [grouped Smith register](https://github.com/eliottcassidy2000/abstract-structures/commit/ef0ef200574c7d214f7451bdac0a7e67544846ed) counts simultaneous local elliptic marks; the [two-place example](elliptic_register_depth_inflation_and_split_prime_channels_20261213.md) distinguishes a one-generator line from a full split-place module. Here is an actual elliptic example with **four split places**, where every proper projection is full at every precision, but the joint image has any prescribed finite index 11^N. All four displayed generators are individually primitive at every place. We also get the exact height cost for the direction the projections miss.

## Four genuine arithmetic characters

Let K=Q(√3,√14) and E:Y²=X³−25X. Use the rational and three sign characters of Gal(K/Q) on these four points:
```
P₀ = (−4,6)
P₁ = (20,50√3)
P₂ = (9,6√14)
P₃ = (7,2√42).
```
They lie on E directly. The prime 11 is good and splits completely; choose the completion where the square roots of 3 and 14 are 27 and 16 modulo 11², so their product is 69. The other completions independently change the two signs.

In this completion the reductions of the four P_i have orders (6,3,3,6). Put B_i=6P_i. The leading formal digits for t=−X/Y are
`t(B_i)/11 mod 11 = (9,5,6,4).`
The replay below checks them from affine additions with unit denominators at the shorter steps. In particular each B_i has infinite order and lies at exact formal depth one. At the other completions the columns change signs according to their characters, since conjugation sends B_i to ±B_i. Under the depth-one [formal logarithm](https://www.math.ens.psl.eu/~benoist/refs/Silverman.pdf#page=150), divide by 11 and write λ_i for the four resulting entries at the chosen completion. Each λ_i is a Z_11 unit. Across the four completions the column matrix is
```
H diag(λ₀,λ₁,λ₂,λ₃),    H = [1 ε η εη]_(ε,η∈{±1}).
```
The character matrix satisfies HᵀH=4I. Thus its determinant, of absolute value 16, is a unit at 11. The closure of Γ=⟨B₀,B₁,B₂,B₃⟩ in these normalized coordinates is all Z_11⁴. This uses density of Z⁴ in Z_11⁴, not a claim that Γ is the entire Mordell–Weil group. The four points are independent, either by the unit matrix or by their distinct Galois characters.

## Hide the direction while retaining every proper chart

For N≥1 take the displayed generators
`11^N B₀+B₁, B₁, B₂, B₃.`
Every generator is primitive at each marked place: its normalized logarithm has nonzero mod-11 entries in every row. Yet the subgroup Γ_N has coefficient of B₀ divisible by 11^N. In normalized local coordinates the exact closure becomes
`Λ_N={ (z₁,z₂,z₃,z₄)∈Z_11⁴ : z₁+z₂+z₃+z₄ ≡ 0 mod 11^N }.`
Indeed the unchecked sum is 4λ₀ times the B₀ coefficient; the other characters sum to zero. Therefore at normalized precision 11^k the number of outputs is exactly `11^(4k−min(k,N))`, and the four Smith entries are (1,1,1,11^N). Every proper projection of Λ_N is the full product: choose any omitted coordinate to cancel the sum. This equality of images holds even under separately specified integer precisions at the different places. It does not assert that the raw marked generator columns coincide after projection.

**The height distinction.** The Néron–Tate height pairing on the B_i is diagonal: for i≠j a Galois element acts with opposite signs on the two characters, and the pairing is Galois-invariant. Every Q∈Γ_N with nonzero B₀ coefficient therefore has height at least `11^(2N)·ĥ(B₀)`, attained by 11^N B₀. In contrast, any prescribed proper projection at normalized precision 11^k can be matched with B₀ coefficient **zero** and height O(11^(2k)), independently of N. For three places, the 3×3 matrix of the three nontrivial characters is invertible mod 11: its determinant is a cofactor of H, of absolute value 4, times units. Solve for the three coefficients mod 11^k and take small integer representatives. Fewer places can be padded to a three-place prescription. So arbitrarily large joint index and its height cost are both invisible to bounded-height tests on every proper chart. This is a constructed subgroup defect, not a saturation or absolute-shtuka result.

At the purely linear level the odd-prime control is sharp in the sense that this character change is not integral-invertible at 2: H is the tensor square of the 2×2 sum/difference matrix, with Smith entries (1,2,2,4) before introducing λ_i. This records why a two-adic version must pay for changing coordinates; no split arithmetic example at 2 is assumed here.

## Short exact replay of the four local columns

```js
function model(B){
 const m=x=>(x%B+B)%B,inv=x=>{for(let i=1;i<B;i++)if(m(i*x)===1)return i;throw Error("unit");};
 const add=(P,Q)=>{if(!P)return Q;if(!Q)return P;
  const [x,y]=P,[z,w]=Q;if(x===z&&m(y+w)===0)return null;
  const l=x===z?m((3*x*x-25)*inv(2*y)):m((w-y)*inv(z-x)), X=m(l*l-x-z);
  return [X,m(l*(x-X)-y)];};
 return {m,inv,add};
}
const F=model(11),J=model(121);
if(27**2%121!==3||16**2%121!==14||69**2%121!==42||27*16%121!==69)throw Error("square roots");
const P=[[-4,6],[20,50*27],[9,6*16],[7,2*69]].map(R=>R.map(J.m));
const orders=[],out=[];
for(const U of P){
 if(J.m(U[1]**2-U[0]**3+25*U[0]))throw Error("point");
 const V=U.map(F.m);let R=V,n=1;while(R){R=F.add(R,V);n++;}orders.push(n);
 const i=Math.floor((n-1)/2), j=n-i,A=[null,U];
 for(let k=2;k<=j;k++)A[k]=J.add(A[k-1],U);
 const [x,y]=A[i],[z,w]=A[j];
 const t=J.m((z-x)*J.inv(w-y)); // 1/secant slope mod 11²
 if(t%11!==0||t===0)throw Error("depth");
 out.push((t/11)*(6/n)%11);
}
if(orders.join()!=="6,3,3,6"||out.join()!=="9,5,6,4")throw Error("log digits");
```
The last step uses the fact that the secant denominator has valuation exactly one and numerator a unit. The sum has abscissa of valuation −2, so its formal parameter is the reciprocal slope mod 11². This tests only formulas on the explicitly displayed points.

## Three archive checks

- [Factorial Vandermonde](https://github.com/eliottcassidy2000/math/blob/4d75dacde56b33339fc41042a014f9552db8b34d/05-knowledge/results/factorial_vandermonde_all_power_benchmark_thm3365.out): a signed alternating register survives after scalar probes lose the sign. Here separating characters keeps the one direction missed by the proper projections.
- [Conformal receipt repairs](https://github.com/eliottcassidy2000/math/blob/4d75dacde56b33339fc41042a014f9552db8b34d/05-knowledge/results/collatz_fusion_helpers_20261005.md): the right invariant must retain the full charged endpoint vector. A per-chart fit here can similarly omit a global constraint; the new height estimate quantifies exactly which coefficient is unpaid by the projections.
- [Petersen higher-cover rounding](https://github.com/eliottcassidy2000/math/blob/4d75dacde56b33339fc41042a014f9552db8b34d/05-knowledge/results/petersen_higher_cover_odd_orbit_rounding_20261211.md): more sheets do not by themselves erase an odd-orbit obstruction. In the present setting it is the rank of the joint generator register, not the number of places, that removes the relation.
