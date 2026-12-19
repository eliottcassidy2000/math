# Two missing fold addresses: the exact span

**Proved in the free integer-fold model.** Let k≥2, d≥1, and target {0,d}. Among k nonnegative-integer absolute folds whose input preimage misses exactly two relative to full capacity 3·2^(k−1), the minimum span is
```
2^k(d+1)−2 − max(4,2d),
```
except k=2,d=1, where the span is 3 (saving 3). This is the next case of the [single-missing-address law](https://github.com/eliottcassidy2000/math/blob/11090ad5707897134d33846a5dbe8b9f99d29446/research/gilbreath-fold-single-missing-address-sharp-span.md) and uses the [saturated Ferrers box](https://github.com/eliottcassidy2000/math/blob/a0b0c6db968a57b24de9f753bf3cf7372128905a/research/hadamard-gilbreath-fold-saturation-signed-exponent-box.md).

Let A_i be the surviving backward packet immediately before fold i. By the defect expansion the only possibilities are ℓ₁=2 or ℓ₂=1, with the other deficits zero. For a saturated suffix of j folds let M₀(j)=2^j(d+1)−2, the minimum possible top input. If the suffix's input must exclude zero, the minimum top is M₀(j)+1. Both follow by taking the smallest possible suffix creases and raising the entrance by one for strict positivity. The three highest inputs of any saturated suffix have successive gaps d,d: their terminal signs are +d,0,−d; changing an internal suffix sign costs at least 2(d+1). This includes a single fold.

## Two losses at the entrance

Write M for the maximum of the saturated A₂. If A₂ contains zero, one loss is its coalescing pair, and the other must cut the top reflection. The span is M+(M−d)=2M−d, minimized at M=M₀(k−1), with c₁=M−d. This saves d+2. If A₂ is strictly positive, both losses are top reflections; the span is M+(M−2d)=2M−2d. Use M=M₀(k−1)+1 and c₁=M−2d, saving 2d. These bounds are attained at the named creases.

## One loss at the second fold

For k≥3, A₃ is saturated, and since the entrance is lossless A₂ must exclude zero. If A₃ contains zero, the loss at fold 2 must be its coalescing pair with no top reflection cut. Writing M=max A₃, c₂ must exceed M to avoid zero in A₂. With c₂=M+1 and M=M₀(k−2), the first fold doubles the top of A₂ to give span 4M+2, saving 4.

If A₃ excludes zero, fold 2 cuts just the top reflection and needs c₂≥M−d+1 to keep the next reflection strictly positive. This is feasible iff d≥2, and the span 2(c₂+M) is minimized at M=M₀(k−2)+1, c₂=M−d+1, saving 2d. The first crease can be the largest input of A₂ in either subcase. For k=2 the loss is at the target itself: 0<c₂<d, so d≥2 and the span is 2(d+c₂)≥2(d+1), again saving at most 2d. Combining branches gives the formula and exception.

The sharp width differs from the [marked-origin near-halving cost](https://github.com/eliottcassidy2000/math/blob/4d6732faa208325c9d09459cc03c468bdffd91f9/research/gilbreath-near-halving-crease-defect-and-marked-origin.md) and the [capped forward wall synchronization](https://github.com/eliottcassidy2000/math/blob/220a955c5b2442c91459b08809f8e77caa472fca/research/weil-gilbreath-wall-synchronization-with-bulk-height-caps.md): here two inverse addresses may be sacrificed, but the target states stay named. The [ternary price for full packets](https://github.com/eliottcassidy2000/math/blob/a8c7734a2eacaa279c3fd20ec6f5b80e13b23769/research/cauchy-gilbreath-saturated-fold-ternary-sieve-span.md) is an additional sieve guard, not included in this optimum. Finite replay confirmed k=2,3,4 and d=1,…,6 for suffix creases up to full span and entrance cuts at packet breakpoints. This gives no realization by consecutive prime gaps.
