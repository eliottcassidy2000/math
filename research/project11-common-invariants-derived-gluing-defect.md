# The ordinary common-invariant tower has a nonzero derived gluing defect

[Euler's fixed coordinate](https://github.com/eliottcassidy2000/math/blob/cd500671c2c02ce4da54d247ec27e3cffc6df786/research/euler-project11-common-invariant-single-generator-coordinate.md) writes the ordinary common translation–derivative invariants in Z=x^p−x at every precision. The [filtered digit chart](https://github.com/eliottcassidy2000/math/blob/2329223e83e91cddf15957cc84b18bbb943a665c/research/project11-sharp-common-block-invariants-digit-chart.md) shows how large degree can escape when precision rises. The ordinary tower has **no nonconstant coherent invariant**, but it has a **nonzero derived inverse-limit obstruction**. Both groups can be computed exactly. This is an ordinary algebraic comparison, not a construction of higher Witt shtukas.

Discard the constant summand, and let A_k be the positive-exponent invariant module modulo p^k with reductions as transitions. For n≥1 put v_n=v_p(n). The coefficient ideals are
```
A_k = ⊕_(n≥1) p^max(0,k−v_n) (Z/p^k) · Z^n.
```
The ordinary inverse limit of A_k is zero: at a **fixed** exponent n, its coefficient must vanish modulo every requested precision after passing to a sufficiently high level. It does not follow that differences of local lifts can always be solved simultaneously. In fact, writing c₀ for p-adic sequences tending to zero,
```
lim¹ A_k ≅ { (a_n)∈∏ Z_p : p^v_n a_n→0 } / c₀ .
```
For several variables use multi-indices e≠0 and v_e=min_i v_p(e_i). The sequences tend to zero as total exponent tends to infinity. The constant summand, if restored, gives Z_p in the ordinary limit and has no derived obstruction.

## Direct proof via a named ambient lift

Let B_k=(Z/p^k)[Z]_{>0} be the ambient finite-support module. Define the diagonal map W by multiplication by p^v_n at exponent n. Then A_k=ker W and C_k=im W. The B transitions are surjective, and
```
lim B_k = c₀,
lim C_k = { (c_n)∈c₀ : c_n∈p^v_n Z_p for every n }.
```
For the latter equality, at each level every finite-support coefficient meeting that coordinate divisibility has a finite-support preimage. Taking the limit uses the same degree coordinates, not unrelated lifts.

One can obtain the quotient without assuming any derived-limit machinery. An obstruction class is a sequence a_k∈A_k modulo sequences of the form b_k−reduce(b_(k+1)) with b_k∈A_k. Solve this same difference equation first in B_k, choosing ambient lifts b_k recursively by surjectivity. Applying W produces a compatible sequence in C_k. Changing the ambient solution changes this compatible sequence by the image of an element of lim B_k. Conversely lift any compatible C sequence to B level-by-level; the consecutive differences are in A. These constructions are inverse on the quotient. Dividing coefficientwise by p^v_n gives the displayed weighted-sequence formula.

For an explicit obstruction, take the discrepancy at level k to be Z^(p^k), which belongs to A_k. If invariant b_k solved the difference equations, their first-level value would have coefficient 1 at every degree p^k in the marked Z-coordinate: telescope down to a high level, where the contribution at any previously fixed exponent vanishes mod p. That is impossible for a polynomial. Equivalently the displayed quotient contains the sequence equal to 1 at n=p^j and zero elsewhere: it is not in c₀, but after multiplication by p^v_n it tends to zero. For bounded degree the discrepancy disappears, because for any fixed lower precision k a sufficiently high transition has zero nonconstant image. Thus the unbounded tower is genuinely different from each bounded-degree comparison.

The distinction is exactly a common-frame comparison of one marked lift across every level; the phenomenon is missed by looking only at each rank. It has concrete parallels in [the marked residue-tree precision](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005), [the finite-precision degree boxes](https://github.com/eliottcassidy2000/math/blob/c3dfdeba5dd306bc8e5214488769e6ffa5cae8fb/research/project11-translation-smith-periodic-blocks-every-layer.md), and [the same-minor height comparison](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd). No estimate of heights and no statement about higher Witt gluing follows here.

## Exact degree cost of a nonzero marked lift

A fixed invariant F∈A_k lifts to level k+r in the common invariant tower if and only if every nonzero marked coefficient c_n modulo p^k, with w_n=v_p(c_n)<k, satisfies v_n≥k+r−w_n. Necessity follows because every lift of that coefficient has exactly the same valuation w_n; sufficiency uses the same representative at each marked exponent. Extra higher-degree terms cannot repair a failed coefficient in this coordinate. In particular, the least ordinary x-degree of any lift that preserves a nonzero coefficient of valuation w modulo p^k is p^(k+r−w+1). It is attained by the single coordinate p^w Z^(p^(k+r−w)). This is an exact degree fence across one comparison, distinct from any arithmetic or Archimedean height estimate. It explains quantitatively how the explicit derived obstruction evades every fixed degree cutoff.
