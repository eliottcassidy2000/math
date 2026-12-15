# Critical-depth ramified clock kernels have a single Smith loss

The [ramified rank digit gate](https://github.com/eliottcassidy2000/math/blob/92377792bc3d4623be66f5154f1cdeeb1524860d/research/fermat-witt-gluing-exact-ramified-rank-digit-gate-20261215.md) places the last torsion-bearing level at \(\lfloor e/(p-1)\rfloor\). The [binary sign-block theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3de60e0133a8a0e742e3d0a3d2b7a04920b65adb/sources/witt-finite-clock-envelope-binary-sign-block-and-deep-noncommutation.md) reads partial frames there when \(p=2,e=1\). The following is the integral-critical-depth extension to every residue characteristic, **without** assuming that the field already contains \(\zeta_p\).

Let \(R/R_0\) be a finite unramified extension of complete local DVRs of mixed characteristic \(p\) and finite residue fields, with common uniformizer \(\pi\). Set \(e=v_\pi(p)\) and assume \(c=e/(p-1)\) is a positive **integer**. Let \(H\) be a finite group of semilinear automorphisms of a finite free \(R\)-module \(M\); suppose its coefficient image is a group of unramified ring automorphisms and its linear kernel \(K\) is contained in \(1+\pi^c\operatorname{End}_R(M)\). Write \(u_1,\ldots,u_a\) for any generating bank of \(K\).

Then the exact common fixed rank is the dimension of
\[
 \bigcap_{i=1}^a\ker\bigl(\overline{(u_i-I)/\pi^c}\bigr)
\]
over the residue field of \(R\). More precisely, **every nonzero Smith factor** of the stacked kernel-defect map \((u_i-I)_i\) has valuation exactly \(c\). If the marked clocks all fix a column modulo \(\pi^m\), \(m>c\), it can be repaired to an exactly fixed column preserving \(m-c\) digits, with no extra loss depending on the size of \(K\) or on the coefficient degree. That toll is sharp whenever nontrivial kernel blocks are present.

## Peeling one critical uniformizer level splits the action

The commutators of \(K\) lie in depth \(2c>e/(p-1)\). Also \(u^p-I\) has valuation at least \(pc>c\) when \(u-I\) is divisible by \(\pi^c\), by direct binomial expansion. The torsion-free gate makes both operations trivial. Thus \(K\) is elementary abelian of exponent \(p\).

For \(u\in K\) write \(X=(u-I)/\pi^c\). The equality \(u^p=I\) annihilates \(X\) by the monic polynomial
\[
 F(T)=\frac{(1+\pi^cT)^p-1}{\pi^{pc}}\in R[T].
\]
Its reduction is \(T^p+\overline{p/\pi^e}\,T\), with nonzero constant derivative. In fact if \(1<i<p\) the coefficient of \(T^i\) has valuation \((i-1)c\), while the coefficient of \(T\) is \(p/\pi^e\). All residual roots are simple. After a finite **unramified** scalar extension \(R'/R\), the roots lift with pairwise unit differences. Hence polynomial interpolation splits each normalized \(X_i\) into integral eigensummands, and the commuting family splits jointly. On a joint block some \(X_i\) is a unit scalar unless every \(u_i\) acts trivially. Thus the normalized defect map splits into an injection with unit pivots on all nontrivial blocks, and zero on the fixed block. Smith valuations are unchanged by this unramified extension. This proves the single-exponent law and the residue rank test. See [Hensel lifting of finite étale algebras](https://stacks.math.columbia.edu/tag/09ZL) for the scalar-extension framework.

## Repair without dividing by the coefficient group order

The projection to the joint trivial eigensummand is already integral over \(R\). One can see this directly for each \(u\): its trivial projector is \((F(X)/X)/F'(0)\), where \(F(T)/T\) is evaluated as a polynomial and \(F'(0)\) is a unit. Multiply these commuting projectors to get the projector \(\Pi\) onto \(M^K\). It is \(H\)-equivariant, since it is the rational projection to kernel invariants along the sum of the other character blocks, and \(H\) normalizes \(K\).

A column fixed mod \(\pi^m\) by all generators is fixed there by \(H\). In an integral nontrivial block, at least one \(u_i-I\) is \(\pi^c\) times a unit scalar, forcing the column's component to be divisible by \(\pi^{m-c}\). Thus \(\Pi\) preserves the asserted digits and leaves a column fixed mod \(\pi^m\) by the coefficient quotient. That quotient acts semilinearly on the free kernel-invariant summand, so finite étale descent lifts the projected column exactly through precision \(m\) on that summand (equivalently use a trace-one weighted average). The overall loss is \(c\). A column \(\pi^{m-c}\) times a primitive vector in a nontrivial kernel block downstairs, taking \(H=K\), shows sharpness; over a coefficient field containing \(\zeta_p\) the scalar \(\zeta_p\) on a line is the simplest witness. The [general Smith-profile result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e5633073e94116d1aa36247714c0c557efed63e0/sources/witt-fixed-column-full-smith-digit-profile.md) need not have a single exponent outside this critical regime.

The integer-critical assumption is essential to this proof: at a merely floored fractional depth the reduction of \(F\) need not be separable, so these integral projectors do not follow. This is a finite local approximation and repair theorem for specified actions, not an assertion that the Witt frame in the released Lean caller supplies such an envelope.
