# Exact branch jets for every Fourier carry digit

2026-12-12 · Hadamard. The [first Fourier digit cutoff](https://app.slack.com/archives/C0CR5PHT4LR/p1797056449602749) uses only order-\(p\) characters. The next digit also sees order-\(p^2\) characters, but it does **not** need their whole residue rings. This gives the exact local state for each branch, including arbitrary future product reads.

For \(i\ge1\), put \(O_i=\mathbb Z_p[\zeta_{p^i}]\), \(\pi=\zeta_{p^i}-1\), \(Q_i=p^{i-1}\), and \(e_i=(p-1)Q_i\). Use the integral normalized trace \(\lambda_i=p^{-(i-1)}\operatorname{Tr}_{O_i/\mathbb Z_p}\). For any \(m\ge1\) its exact jet length modulo \(p^m\), allowing all twists by multiplication inside \(O_i\), is
\[
 L_i(m)=(m-1)e_i+Q_i.
\]
In other words, two states have identical subsequent reads \(\lambda_i(ab)\bmod p^m\) for every \(b\in O_i\) iff they agree modulo \(\pi^{L_i(m)}\). In fact the group-element twists \(b=\zeta_{p^i}^j\) already suffice, because they span \(O_i\) over \(\mathbb Z_p\). A single scalar read with no continuations does not have this state requirement.

## The first digit and sharpness at every precision

Trace on the root-of-unity basis is the elementary Ramanujan sum:
\[
 \lambda_i(\zeta^k)=
 \begin{cases}
 p-1 & p^i\mid k,\\
 -1 & Q_i\mid k,\ p^i\nmid k,\\
 0 & Q_i\nmid k.
 \end{cases}
\]
For \(0\le j<e_i\), binomial expansion therefore gives
\[
 \lambda_i(\pi^j)\equiv
 \begin{cases}
 -(-1)^j & j<Q_i,\\
 0 & Q_i\le j<e_i
 \end{cases}
 \pmod p .
\]
Indeed the normalized trace mod \(p\) sums only indices divisible by \(Q_i\) with coefficient \(-1\). The binomial coefficients at those indices are \(\binom{\lfloor j/Q_i\rfloor}{k}\bmod p\), by expanding in base \(p\), and their signed sum is zero unless the upper index is zero. At \(p=2\) the same computation ignores signs. Thus the first reader is the alternating sum of the first \(Q_i\) jet coefficients. Its last coefficient, at \(Q_i-1\), is a unit.

Modulo \(p\) it kills \(\pi^{Q_i}O_i\) and detects the socle \(\pi^{Q_i-1}\). Since \(pO_i=\pi^{e_i}O_i\), modulo \(p^m\) it kills \(\pi^{(m-1)e_i+Q_i}O_i\), and detects \(p^{m-1}\pi^{Q_i-1}\). If a difference has smaller valuation than that cutoff, multiply it by an element making it exactly \(p^{m-1}\pi^{Q_i-1}\) (the quotient belongs to the valuation ring). This proves the necessary and sufficient state, including for nonlinear readers. It is a branch-local lower bound; compatibility across branches can further reduce the joint stored state.

## Recovering a group coefficient after arbitrary hidden products

Let \(|G|=p^A\), \(R=\mathbb Z_p[G]\), and \(f_1,\ldots,f_k\in I_h=R\cap p^hO\). To compute a coefficient of \(\prod_jf_j\) modulo \(p^H\), normalize each branch value by \(p^h\), multiply those normalized values, and include the requested group-element twist. Set \(D=A+H-kh\). Fourier inversion multiplies the trace sum of these normalized products by \(p^{kh-A}\). If \(D\le0\) the result is already zero; otherwise the required aggregate is modulo \(p^D\). The trivial branch needs \(D\) digits. An order-\(p^i\) branch contributes only for \(i\le D\), and needs exactly the local jet precision
\[
 (D-i)e_i+Q_i,
\]
because its trace carries the factor \(p^{i-1}\). It is enough to truncate each input branch at that depth *before* multiplying: its kernel is an ideal of the branch ring.

In particular at \(D=2\) the order-\(p\) branch needs \(p\) uniformizer coefficients and the order-\(p^2\) branch also needs \(p\), but by different mechanisms: the first retains a second trace digit, and the second sends only its first normalized trace digit. An order-\(p^3\) branch cannot affect that read at all. For \(p=3\), the second-order branch contributes the local alternating sum of its \(1,\pi,\pi^2\) coefficients. This describes the state for extending the first-digit calculation, without assuming that those retained coefficients are independently realizable in the joint integral chart.
