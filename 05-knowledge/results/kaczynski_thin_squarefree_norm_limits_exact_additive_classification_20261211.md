# The additive norm limit of an arbitrary thin prime ladder

Fix an increasing sequence of odd squarefree conductors \(N_i\),
adjoining one prime at a time. For a fixed odd prime \(p\), take
the inverse limit under the actual trace of the \(p\)-primary
part of the cubic comparison cokernel. Put
\[
 L_i=\operatorname{ord}_{N_i}(-2),\qquad
 h_i=v_p((-2)^{L_i}-1),\qquad
 c_i=\varphi(N_i)/L_i .
\]
If all \(h_i=0\) the limit is zero. Otherwise discard the initial
zero levels. Both sequences are nondecreasing. With
\(h=\sup h_i\) and \(c=\sup c_i\) (allowing countably infinite product
when \(c\) is unbounded), the limit as a topological module **without
its deck** is exactly
\[
 \begin{cases}
  (\mathbb Z/p^h)^c,&h<\infty,\\
  \mathbb Z_p^c,&h=\infty .
 \end{cases}
\]

**Proof.** In the squarefree basis each stage is
\((\mathbb Z/p^{h_i})^{c_i}\). On adjoining \(q\), the number of
cycles is multiplied by \((q-1)/k\) where
\(k=L_{i+1}/L_i\mid(q-1)\), and the trace is surjective, by
[Gauss's explicit transition](gauss_cubic_pants_squarefree_transition_norm_split_20261211.md).
Any surjective \(\mathbb Z_p\)-linear map from a free module over
\(\mathbb Z/p^{h_{i+1}}\) to one over
\(\mathbb Z/p^{h_i}\) can be made coordinate reduction followed by
projection, with **any previously chosen target basis**. Lift that
basis and complete mod \(p\) by a basis of the mod-\(p\) kernel.
The added vectors can be adjusted by the chosen lifts to put their
images exactly to zero, without changing them mod \(p\).
The resulting basis proof uses invertibility mod \(p\).
Choose bases inductively and take the limit coordinate by coordinate.

Once \(h_i>0\), LTE gives
\[
 h_{i+1}-h_i=v_p(L_{i+1}/L_i)
 =\big(v_p(\operatorname{ord}_q(-2))-v_p(L_i)\big)_+ .
\]
In particular on Euler's fully split ladder, with
\(q\equiv2\bmod|(-2)^{L_i}-1|\), each old positive \(h_i\) is frozen
forever. Thus these fully equivariantly split ladders cannot carry
a nonzero torsion-free \(p\)-adic coefficient coming from their
\(p\)-primary defects, regardless of how many sheets are retained.
One can at the same time guarantee \(c_{i+1}\ge2c_i\):
also impose \(q\equiv1\bmod8\), so \(-2\) is a square mod \(q\)
and \(k\le(q-1)/2\). The residue requirements are compatible
by CRT, and the resulting congruence class contains arbitrarily
large primes. The \(p\)-primary limit is then a countably
infinite product at the *finite* exponent first established there.
Conversely, any ladder whose prime-arrow weights toward \(p\)
are unbounded has a torsion-free \(p\)-primary limit in these
coordinates but must incur infinitely many nonsplit marked
transitions after \(p\) has entered the defect.

The basis here is deliberately nonequivariant; it does not evade
the obstruction to a finite-dimensional quotient retaining the
full deck. It separates failure of finite rank from failure to
produce any \(p\)-adic free direction at all.
