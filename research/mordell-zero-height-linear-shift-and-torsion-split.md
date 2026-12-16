# A linear zero-height Mordell shift off small torsion

The [binary-polynomial construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/aa6cf6ea874c4bfe94fe843db79e5b0bc39660f9/sources/mordell-littlewood-offord-zero-height-polynomial-shift.md) avoids all U prescribed cancellations at nonzero branch values using degree U². There is a **deterministic degree-U construction whenever no effective branch value is a nontrivial root of unity of order at most U**. In the mixed case the quadratic term can be confined to the torsion portion, with a separate stride cost. This is an algebraic refinement of the source interface, not a Lean rebuild or a new Mordell height theorem.

## Count effective forbidden records

Fix the constant coefficient c∈K to handle the branch at zero; a polynomial with zero constant term cannot affect that branch. At each nonzero branch value b let r be the negative derivative residue from an unramified sheet, as in the [exact cancellation count](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d9a925972a93f646447ca820f0b1b550252ce9d3/sources/heraclitus_mordell_norm_exact_ramification_shift_tariff_20261216.md). The sheet causes cancellation iff ℓ(b)=r.

For polynomials of the form c+q(t), q∈t Z[t], discard every r for which r−c does not lie in b Z[b]. In particular, r not in K(b), or r−c nonintegral when b is an algebraic integer, is automatically safe. Deduplicate equal (b,r) and then retain just one record from each Gal(Kbar/K)-orbit of pairs: evaluating polynomials over K commutes with Galois, so success on a representative implies success on its entire orbit. These operations only remove logically redundant tests. They do not identify distinct forbidden values at one branch. The counts below can be taken after this filtering, or simply use the original larger counts.

## Prefix family with a sharp collision description

For k=0,…,U take ℓ_k(t)=c+∑_(j=1)^k t^j. It spends just degree U, with all nonconstant coefficients in {0,1}. For k>l and b≠0, the difference of evaluations is

    b^(l+1) (1−b^(k−l))/(1−b)        (b≠1),
    k−l                            (b=1).

At any nonzero b which is not a nontrivial root of unity of order ≤U the U+1 evaluations are distinct. Every forbidden value then rules out at most one index k, so one candidate avoids all U records. At a nontrivial root of order q, evaluation collisions are *exactly* k≡l mod q. This also gives a finite exact test for the prefix menu even when some smaller roots of unity occur: every forbiddance is either a single index at a nontorsion value or an entire residue class at a torsion value. For instance at b=−1, forbidden values c and c−1 eliminate the entire menu; this is a genuine obstruction to the menu, not to general binary polynomials.

## Separate the two types of branch

Suppose there are u effective records at roots of unity and v at non-root-of-unity values. Let L be a common multiple of the orders of the torsion branch values (including order one if present). First choose a core ℓ₀(t) safe at all torsion records, with nonconstant coefficients in {0,1} and degree m≤min(u²,Lu). The first bound is the binary Littlewood–Offord argument. For the second, use prefixes in powers t^L, whose evaluation at every torsion value is c+k, hence injective in k. Set m=0 if u=0.

Keep that core fixed and take

    ℓ_k(t) = ℓ₀(t) + t^(m+1+k)(1−t^L),       k=0,…,v.

The extra packet vanishes at every torsion branch and at zero. At a non-root of unity b, the multiplier 1−b^L is nonzero and the powers b^k are distinct. Every remaining record kills at most one index. The two signed coefficients lie strictly beyond the support of ℓ₀, so they cause neither a coefficient collision nor a height charge. The degree cap is m+1+L+v; if v=0 use the core alone. A choice of a smaller group of torsion records for the core works too if b^L=1 on the core and every omitted root has order >v and does not divide L. Indeed b^k is then injective over the tail menu. The construction helps most when the troublesome torsion orders have a small common multiple. It does not bound L unconditionally by the available source degree; retain the quadratic construction if the stride is too large.

## Source boundary

In the pinned [WeightedCurveData definition and arithmetic height ledger](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/27f503132a1e1376bd250e5b37119efe12c8e033/Edition/P/Arithmetic/N/NumberFieldCurveHeightStatementsPart2.lean#L18-L56), the source compares the two norms but prices the sum of the coefficient heights of a homogeneous λ of degree a−1. Whenever the selected affine polynomial fits degree a−1, homogenization gives exactly such a λ; coefficients 1 and −1 both have zero height. Every successful candidate preserves the finite denominator by the same pole argument as the binary shift. This only changes how the polynomial is chosen. It neither verifies a revised Lean theorem nor improves the final arithmetic absorption constants. The shift at zero still costs h(c) if c must be changed.

The [loss-eliminant perspective](https://github.com/eliottcassidy2000/absolute-shtuka/blob/675e3eb126e1d14fc7f5329c94c431c468d6fee4/sources/mordell-shift-loss-eliminant-and-projective-height.md) prices any accepted specialization by denominator degree lost. Here a simpler structured family has one-index failures off torsion and exact periodic failures on torsion. It is useful to keep those apart rather than apply the same concentration bound to both.
