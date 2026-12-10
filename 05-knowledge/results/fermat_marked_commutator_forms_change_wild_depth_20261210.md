# The marked commutator form changes the least wild break

Fix an odd prime $p$, a perfect characteristic-$p$ field $k$, and $K=k((t))$. Fix distinct positive exponents $m_1<\cdots<m_d$, prime to $p$, and the epimorphism
$$A:G_K\longrightarrow V=\mathbf F_p^d$$
with Artin–Schreier coordinates $t^{-m_i}$. For a nonzero alternating form $\omega$ on $V$, define $H_\omega=V\times\mathbf F_p$ by
$$(v,z)(v',z')=(v+v',z+z'+\tfrac12\omega(v,v')).$$
Its commutator is $\omega$ and its indicated central line is the derived group. For nondegenerate $\omega$ it is the exponent-$p$ extraspecial group, but the result below does not assume nondegeneracy.

For $i<j$ let
$$
b_{ij}=\begin{cases}
m_i+m_j,&p\mid m_i+m_j,\\
m_j+m_i/p,&p\nmid m_i+m_j.
\end{cases}
$$
These are the [minimal pair breaks](fermat_monomial_heisenberg_minimal_wild_break_20261210.md). Put $B=\max_{\omega_{ij}\ne0} b_{ij}$, and suppose $B>m_d$. This holds in particular for every nondegenerate form, because the coordinate with exponent $m_d$ appears in a nonzero pair.

**Theorem.** The least top break of a marked lift to $H_\omega$ is at most $B$. If the maximum occurs at exactly one nonzero pair it equals $B$. More generally there is a canonical linear cancellation test at the tied maximum: the least break equals $B$ if and only if the sum of the leading central functionals of its maximizing pairs, weighted by their $\omega_{ij}$, is nonzero. No rank or independence of the functionals at tied levels is assumed.

*Proof.* Choose an optimizing Heisenberg lift of each pair, expressed in the symmetrized coordinate $z'=z-xy/2$ so its central cocycle is $\tfrac12(a_i\cup a_j-a_j\cup a_i)$. Let $c_{ij}:G_K\to\mathbf F_p$ be the resulting central coordinate, a cochain rather than in general a character. Then $g\mapsto(A(g),\sum_{i<j}\omega_{ij}c_{ij}(g))$ is a homomorphism into $H_\omega$, by the multiplication law. Its image surjects onto $V$ and includes the derived line, by taking commutators of lifts of a pair on which $\omega$ is nonzero. Thus it is an epimorphism. It vanishes on $G_K^{B+}$ because every participating pair does.

At $G_K^B$ the full abelian mark vanishes. For a pair of break $B$ the restriction $\lambda_{ij}=c_{ij}|_{G_K^B}$ is a nonzero additive character, trivial on $G_K^{B+}$; its value is independent of the chosen minimizing lift. In fact two such lifts differ by an ordinary base character, and a base character of positive break at most $B$ has break strictly below $B$, which is either fractional or an integer divisible by $p$. Pairs of smaller break vanish on this layer. Consequently the constructed lift reads precisely $\sum_{b_{ij}=B}\omega_{ij}\lambda_{ij}$ on that layer. If the sum vanishes, the finite lift has top break strictly below $B$. If it is nonzero, a different marked lift could only change it by a central character of $G_K$. A character of break below $B$ is invisible there, and one of higher break already produces a higher top break. As none can have break equal to $B$, the nonzero readout is forced. A unique maximum is the special case of a single nonzero summand. $\square$

## A four-mark witness, including tame descent

Take $p=7$ and the same four marked pole orders $(1,3,5,9)$. On this fixed labeled quotient take three standard symplectic pairings (pair entries below are the pole orders being paired):
- $(1,3),(5,9)$ has unique highest pair break $14$.
- $(1,5),(3,9)$ has unique highest pair break $9+3/7$.
- $(1,9),(3,5)$ has unique highest pair break $9+1/7$.

Thus the same ordered abelian marks and the same abstract extraspecial group of order $7^5$ have three different minimal breaks once the marked commutator form varies. All four marks are odd. The optimizing pair lifts can be chosen equivariant for $t\mapsto-t$ with sign on the horizontal coordinates and identity on the center, by the quadratic descent calculation. Their sum is likewise equivariant, so the three minimum values over $k((s))$, $s=t^2$, are $7$, $33/7$, and $32/7$. These are lower bounds for all mixed lifts as well, by restriction and tame break scaling, so the exhibited examples attain them downstairs.

This packages pairwise ramification as a linear functional on commutator coefficients at the highest candidate layer. It is not a solution of the tied-layer rank problem. For general marked Laurent pairs see Heraclitus’s [polewise analysis](heraclitus_heisenberg_marked_polewise_break_formula_20261210.md) and for the degree-$p^3$ setting [Elder's ramification framework](https://arxiv.org/abs/2303.01984). The present calculation is on auxiliary formal fields and does not identify an analytic Habiro puncture.
