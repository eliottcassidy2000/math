# Both ends of a deck retraction can be partially marked

Let \(N,M\) be coprime odd squarefree conductors,
\(A=(\mathbb Z/N)^\times,\ G=(\mathbb Z/M)^\times,\ b=-2\).
As before let \(L=\operatorname{ord}_N(b)\), \(H=|b^L-1|\);
on the \((-2)\)-transport cokernels consider the inclusion from
\(N\) to \(NM\). Require a map back to be equivariant for an old
subgroup \(I\le A\) and invariant for a new subgroup \(J\le G\).
Put \(B=\langle b\bmod N\rangle\), \(d=[B:B\cap I]\), and
\(K_I=\langle b^d\bmod M\rangle\). The least scalar that the
composite can realize on the old defect is
\[
 \gcd(H,|J K_I|).
\]
This interpolates Euler's two formulas: \(d=L\) if the old chart
has no constraint and \(d=1\) if it retains its whole deck.

**Proof.** In the squarefree basis, the transport relation on new
generators is \(e_{ba,bg}=b e_{a,g}\); on the target \(e_{ba}=b e_a\).
The scalar \(b\) is a unit there. Since \(b^d\in I\), combining
transport and equivariance forces the value of a map at
\(e_{a,g}\) to be unchanged when \(g\) is multiplied by \(b^d\).
The imposed new invariance adds \(J\), so the composite on \(e_a\)
is a sum of constant blocks of size \(|J K_I|\), up to the
harmless unit sign from the new trace basis. Conversely, for any
function \(f:G/J K_I\to\mathbb Z/H\) define the map by
\(e_{a,g}\mapsto f(b^{-u}g)e_a\) where
\(a=i b^u a_0\), with \(i\in I\) and \(a_0\) a chosen representative
of \(A/(I B)\). The exponent ambiguity is a multiple of \(d\),
so this makes sense. It satisfies both equivariances and the
transport relation. Taking \(f\) supported on one coset and using
Bézout gives the claimed scalar.

**Optimal marking budget simultaneously at all prices.** Fix \(I\).
At each prime \(p\mid H\) let \(h_p=v_p(H)\), \(k_p=v_p(|K_I|)\),
and \(g_p=v_p(|G|)\). Suppose a scalar loss of valuation at most
\(s_p\) is permitted, where \(0\le s_p\le h_p\).
The constraints with \(s_p=h_p\) are inactive. For every active
prime one must have \(k_p\le s_p\), and if so the least number of
new marked sheets or sheet-blocks is
\[
 [G:J K_I]_{\min}
    =\prod_{\{p:\,s_p<h_p\}} p^{(g_p-s_p)_+}.
\]
Indeed replacing \(J\) by \(J K_I\) does not change the composite
or the mark. In the abelian quotient \(G/K_I\), choose for each
primary component a subgroup of the largest permitted order;
all intermediate prime-power orders exist. More strongly one
fixed composition flag in each primary component gives optimal
choices for **all** budgets, nested under every tightening of
the individual tolerances. No comparability assumptions on
different primes are needed: take the product of the independent
flags. This is a finite marking law, without an archimedean cost
estimate.
