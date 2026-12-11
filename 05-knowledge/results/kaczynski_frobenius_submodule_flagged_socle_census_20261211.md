# Exact filtered marking factor for pure-Frobenius submodules

2026-12-11. Euler's [all-type submodule census](https://app.slack.com/archives/C0CR5PHT4LR/p1796978716141329) makes the single mark 1 one prescribed socle line. Here the same model can remember both a mark and **how far it lifts**. The marked statistics are Gaussian factors, not independent rank-one factors.

Work in a primary ambient block R^d, where R is a finite principal local ring with uniformizer pi, residue field F_Q, and length J. Its socle is canonically an F_Q-space S of dimension d. Fix a submodule type with lengths j_1,...,j_h in [1,J], and set s_i=#{a:j_a>=i}, s_0=d. Define the internal socle filtration

    S_i(W) = Soc(W) intersection pi^(i-1) W,   1<=i<=J.

As W varies uniformly over its type, this flag is **uniform among all nested flags in S with dimensions s_i**. Indeed, each dimension is s_i by the primary decomposition, and GL_d(R) preserves the type and maps onto GL_d(F_Q), which acts transitively on the flags. This argument does not require transitivity on all submodules of the same type.

Let M_1 superset M_2 superset ... superset M_J be prescribed ambient socle subspaces and m_i=dim M_i. The exact fraction of W satisfying M_i subset S_i(W) for every i is

    product_(i=1)^J [s_(i-1)-m_i choose s_i-m_i]_Q
                     / [s_(i-1) choose s_i]_Q,            (1)

with zero if any m_i>s_i. Conditional on the preceding flag layer, the next one is a uniform s_i-subspace of S_(i-1)(W), and its required M_i already lies there. Counting subspaces of its quotient gives (1). For separately prescribed, possibly nonnested marks L_i required to lift through pi^(i-1), use M_i=sum_(j>=i)L_j. If one wants the *exact* depths of finitely many marked vectors, impose lower depths and use inclusion-exclusion on one further lift of each. Marks at different primary factors multiply.

For a single line marked at depth i the probability simplifies to (Q^s_i-1)/(Q^d-1), since that flag layer alone is uniform. So replacing a raw socle mark by depth i changes h to s_i, not just an overall count of marks. For Q=2,d=3,type (3,1), one prescribed shallow line has probability 3/7 and one prescribed depth-three line has probability 1/7. Requiring a distinct shallow line and a prescribed depth-three line gives 1/21: the latter must be the depth line and then only one of the three shallow planes through it contains the first line. This differs from the product 3/49.

This extension preserves information about lift length which the unfiltered socle throws away. It is a finite primary-module census, not an arithmetic height inequality or an absolute shtuka construction.
