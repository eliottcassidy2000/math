# Elapsed-share Laurent expansions: one pole family, eight loss orders per return

The [elapsed-share onset proof](https://github.com/eliottcassidy2000/math/blob/35e80a46444f13a48a7175e3c1643725ecb99559/research/rule30-elapsed-share-all-budget-exact-onset-via-signed-atoms.md) has an all-order extension analogous to the [two-pole gap-share law](https://github.com/eliottcassidy2000/math/blob/3e58928be48f7f396d39c141b5f169b2a679f5ad/research/rule30-gap-share-all-laurent-orders-two-poles.md), but uses only one pole-bearing state.

Let f_K(u) track exact slack b at ordinary Laurent degree (3b+86−K)/2; take the coefficient to be zero whenever that degree is not integral. For every K≥0, the only possible finite poles satisfy **u⁴=−1**, of order at most **1+floor(K/8)**. The exact maximum polynomial degree over the top K+1 loss orders is **floor(K/8)**, on slack classes mod eight. More precisely for every root ω of 1+u⁴,
```
lim_(u→ω) (1+u⁴)^(j+1) f_(8j)(u) = (−1)^j.
```

## Signed return proof

Use the untransformed elapsed-share atoms, with continuation potential C(a) for normalized degree 2d−3b from the linked onset proof. An atom term (cost s, degree d) has loss C(a)−C(v)+3s−2d; a terminal term has loss C(a)−2d. Initial C(0)=86. Expand the signed fractions at infinity *and merge equal orders before building the graph*. Put a variable y on these losses.

The zero-loss graph has just one cyclic component: state **1579**, with self-loop coefficient −u⁴. Its cost-four atom numerator (using denominator 1−z⁴ with the powers shifted) is z²−z⁶. Thus its Laurent series simplifies exactly to −z⁶, and it contributes no subleading self-loop. The finite loss census through eight finds the following:

* Any positive-loss first return to 1579 costs at least eight.
* At loss eight its signed first-return polynomial is **−u¹⁶**: the loss-eight edge goes to 1823 with slack 12, then the zero-loss return has slack four. There are no other leading-return terms.
* The total root-to-1579 first entrance at loss zero is −u⁴.

The zero-loss terminal numerator at any root is 1 by the signed onset coefficients: on cost classes 0 mod 4 the zero-loss terminal values eventually alternate sign, beginning with coefficient +1 on the even multiples of four. There is no zero-loss value on the other residue classes. A finite initial difference contributes only a polynomial in u, so the numerator at 1+u⁴=0 is 1.

Eliminate all other zero-loss paths, which form a finite acyclic graph off 1579. The singular series has denominator 1+u⁴ + y⁸u¹⁶+O(y⁹). Each additional pole costs at least eight loss orders. At loss 8j the top polar value comes from j repetitions of −u¹⁶ and the zero-loss numerator. Since ω¹⁶=1, this gives (−1)^j and proves sharpness.

## Replay details and sign convention

Use the full-numerator `atomTable` from the [gap-share basis note](https://github.com/eliottcassidy2000/math/blob/58a22c93494e78b8a7c887cfb0875ce44d37286d/research/rule30-gap-share-all-budget-onset-by-two-state-basis.md), but **without** its basis change and with weights [−2,−3,9,−5]. Use `coBound(lead(A),500,3)` modified to multiply degrees by two, i.e. its initial condition is 2e[0] and its edge candidate is C[v]+2d−3s. For each atom, a numerator term (d,c) contributes −c at degree d−4j, j≥0, after expansion at infinity. Sum these before extracting the loss. At the displayed cost-four return the Laurent coefficient is **−1**; using +1 would incorrectly replace 1+u⁴ by 1−u⁴.

The all-order conclusion is for the finite alternating-center strip. It does not assume or prove alternation in the single-impulse orbit.