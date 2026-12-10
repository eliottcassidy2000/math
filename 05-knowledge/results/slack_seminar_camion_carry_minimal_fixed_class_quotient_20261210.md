# Sharp carry-jet size for a fixed Camion class

[Gauss's carry quotient](slack_seminar_camion_carry_two_jet_quotient_20261210.md) keeps \(3p\) slots for the unmarked second moment. That is sharp as a *single ring* serving every residue class. For one fixed class the exact smallest ring quotient is usually smaller: if \(e\in\{1,\ldots,p-1\}\) represents \(m-2\bmod p-1\), only \(2p+e+1\) slots are needed. Thus the second moment for \(m=3\) uses \(2p+2\), and for \(m=4\) uses \(2p+3\).

The optimization here preserves a functional on arbitrary group-algebra inputs and therefore also on arbitrary subsequent products; it is not a lower bound for algorithms that only compute one specially structured input.

## General sharp formula

Work over a residue field \(K\) of characteristic \(p\) and use the group algebra \(R=K[X]/(X^{p^2}-1)=K[Z]/(Z^{p^2})\), with \(Z=X-1\). Fix \(0\le s<p\), a nonzero scalar \(\theta\), and let
\[
 L_{m,s}(X^b)=
 \begin{cases}(\theta b)^m q_p(b)^s,&p\nmid b,\\0,&p\mid b.\end{cases}
\]
The convention for \(s=0\) is that the \(q\) factor is one on units. The exponent \(m\) is nonnegative; only its restriction to the units matters. Let \(e\) be the representative of \(m-s\) in \(\{1,\ldots,p-1\}\). Then the smallest **ring quotient** through which \(L_{m,s}\) factors is
\[
 \boxed{K[Z]/(Z^{sp+e+1}).}
\]
It is the coarsest multiplicative state that preserves this readout for arbitrary continuations.

**Proof.** The equality \(Z^p=X^p-1\) translates into a forward difference in the lifted digit \(u\) on \(X^{b_0+pu}\). On a unit fiber, \(q_p(b_0+pu)=q_p(b_0)-u/b_0\) in the residue field. Therefore \(L_{m,s}\) kills the ideal \((Z^{(s+1)p})\), and the last remaining layer has the exact readout
\[
 L_{m,s}(Z^{sp}X^{b_0})=(-1)^s s!\,\theta^m b_0^e
 \quad(0\le b_0<p).
\]
The right side also vanishes at zero because \(e\ge1\). Consequently for \(0\le j<p\),
\[
 L_{m,s}(Z^{sp+j})=(-1)^s s!\,\theta^m
   \left.\Delta^j b^e\right|_{b=0}.
\]
Every quantity is a field computation, even when the starting group ring is large. The last nonzero value occurs exactly at \(j=e\) and equals \((-1)^s s!e!\theta^m\). All ideals of \(K[Z]/(Z^{p^2})\) are the successive powers of \(Z\). Hence the displayed quotient works, and the class \(Z^{sp+e}\) is an explicit witness against every strictly smaller ring quotient. Since a quotient commutes with inversion of units, it can be applied before the strong-component inversion. For a bank of observables, the optimum is the maximum of their individual lengths. In particular the simultaneous optimum is \((s+1)p\) whenever the bank contains \(m\equiv s\bmod p-1\).

This gives a nested filter beyond the fixed three-slot model: the lower \(s\) fiber slots survive in full, while the last slot need only preserve the first \(e+1\) finite differences across residues. For the second Camion carry, substitute \(s=2\) and the same class normalization as in the [audited Camion session](https://github.com/eliottcassidy2000/math/commit/8687b790e400b3cce05e980861261d76ada852cc). This is a sharp precision statement, not a claim that the surviving second moment always simplifies to one Bernoulli number.
