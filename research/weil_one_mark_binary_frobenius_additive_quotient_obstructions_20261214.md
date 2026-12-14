# One ordered mark: the additive trace defect and its exact first realization

Let \(q=2^a\), \(K=\mathbf F_{q^2}\), and \(\sigma(x)=x^q\). With one ordered mark normalized to infinity, a bank is a finite subset \(X\subset K\) in an affine chart. The linear period subgroup is
\[
H=\{v\in K:X+v=X\}.
\]
This is an additive \(\mathbf F_2\)-subspace. The [unmarked two-cycle threshold](https://github.com/eliottcassidy2000/math/blob/8da4bfcda0cf4f871e6fcc66c6bbf76872f348ac/research/pgl2_quadratic_descent_obstruction_sparse_two_cycles_20261214.md) and the [two-mark multiplicative criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/ee5490eee27a5bdfab68b87372ed6fc8aa31fcde/concepts/marks/two-mark-necklace-chart-obstruction.md) suggest keeping the return after factoring out \(H\). Here that yields an additive classification, including exact realizability at its first size.

**Normalize and test.** Every stable one-mark class has an affine representative admitting a stabilizing return \(\tau(x)=x^q+b\). In this chart \(H\) is \(\sigma\)-stable. Put \(T=1+\sigma\), \(W=K/H\), and write \(\overline T\) for the induced operator on \(W\). The exact obstruction is
\[
[\bar b]\ \in\ \ker\overline T/\operatorname{im}\overline T.
\]
It vanishes if and only if the one-mark bank descends. Equivalently, \(Tb\in H\) holds automatically and descent means \(Tb\in T(H)\). The dimension of the obstruction space is
\[
\dim_{\mathbf F_2}(H\cap\mathbf F_q)-\dim_{\mathbf F_2}T(H).
\]
The trace \(b\mapsto Tb\) identifies the quotient canonically with \((H\cap\mathbf F_q)/T(H)\) in this additive normalization. Nonzero classes repair in every even containing-degree multiplier and in no odd one.

**Exact realization at fixed period.** Let \(H\) be any \(\sigma\)-stable period candidate, \(w=\dim W\), \(r=\operatorname{rank}\overline T\), and choose a nonzero obstruction class with representative \(\bar b\). If \(r=0\) there is no set of exact period \(H\) for that return. If \(r>0\), the least number of unnamed points is \(4|H|\), and at that size the number of banks *in the fixed chart with this return* is exactly
\[
\binom{2^r}{2}\,2^{\,2(w-r-1)} .
\]
In particular the first one-mark obstruction has **nine total points** for every \(q\ge4\), and none exists for \(q=2\). This does not count modulo further affine equivalences.

## Proof: why other chart slopes do not erase the trace test

A return initially has form \(x\mapsto c x^q+b\). The norm \(c^{q+1}\) has odd order \(j\). Its \(j\)-th power is still semilinear over \(\sigma\), has linear coefficient of norm one, and preserves \(X\). A scaling conjugacy then makes the coefficient one, by cyclicity of \(K^\times\). This gives \(\tau\). Its square translates by \(Tb\), so \(Tb\in H\), and conjugation preserves the period subgroup via \(\sigma\). Two slope-one returns differ by translation in \(H\). A slope-one return is an involution exactly when its trace is zero, and then it is conjugate to \(\sigma\) by translation because \(T(K)=\mathbf F_q\).

It remains to exclude a hidden involution with a different slope. If there is a pure descended chart, it supplies an affine semilinear involution \(\gamma\) with slope \(c\) of norm one. The ratio \(\gamma\tau^{-1}\) is a linear affine stabilizer of \(X\) with slope \(c\). The norm-one part of the stabilizer's slope group has odd order dividing \(q+1\). Raising to \(q-1\) is a bijection on this part. Hence within the stabilizer we can choose a slope \(d\) with \(d^{q-1}=c\), and conjugate \(\gamma\) by the corresponding affine stabilizer, making the new slope one. Thus descent was already detected by a slope-one involution. This proves the test. Since \(\ker T=\operatorname{im}T=\mathbf F_q\), taking trace gives exactly the quotient asserted. Over an even containing multiplier the equation \(x^q-x=b\) is soluble by trace zero, conjugating the slope-one return to Frobenius. Over an odd multiplier \(u\), a putative chart would give a stabilizing affine return on \(K\) with order dividing \(2u\); its \(u\)-th power would be a semilinear involution over \(K\). The restriction is defined over \(K\) because a nontrivial obstructed bank has at least two finite points, whose images determine the affine coefficients. This contradicts the base obstruction.

## Proof: realize the first possible rank profile

A nonzero obstruction makes the induced affine involution on \(W\) fixed-point-free. Also \(\overline T\) is constant on each two-cycle, since \(\overline T^2=0\) and \(\overline T\bar b=0\). If \(r=0\), the induced return is a nontrivial translation and any invariant set still has a nonzero period. For \(r>0\), one two-cycle also has a nonzero period, so the first possible aperiodic size is four. Take the union of two two-cycles. A four-set in an elementary abelian 2-group has a nonzero period exactly when its four points sum to zero (the condition that it is an affine two-plane). The sum of the four points equals the sum of the two \(\overline T\)-values labelling those cycles. Aperiodicity therefore means distinct labels. There are \(2^r\) labels, each with \(2^{w-r-1}\) cycles, which proves the count. Taking \(H=\mathbf F_2\cdot1\) gives \(w=2a-1\), \(r=a-1\), a one-dimensional obstruction space, and hence an explicit eight-point finite bank whenever \(a\ge2\). For \(a=1\), a nonzero obstruction quotient requires \(H=\mathbf F_2\) and \(r=0\).

This distinguishes a fixed marked class, a descended marked chart, and an exact additive period. The construction asserts no unmarked equivalence, arithmetic Frobenius beyond these finite groups, or absolute shtuka.
