# Exact nonabelian matrix gauge fields and a nearest-neighbor tower

[Shannon's Heisenberg gauge](https://app.slack.com/archives/C0CR5PHT4LR/p1797033255487309) shows that scalar divisors and abelian fields can be insufficient. The exact finite matrix invariant is a **conjugacy class of representations into a finite matrix congruence group**. Every subgroup is achievable over \(\mathbb F_p((T))\); a particularly small explicit multiplier realizes every unitriangular group with only nearest-neighbor coefficients.

## Exact finite matrix gauge theorem

Let \(K\) have characteristic \(p\), \(N,d\ge1\), and \(G_N(R)=I+uM_d(R[u]/u^{N+1})\) with multiplication. Relative Frobenius \(F\) takes \(p\)-th powers of coefficients and fixes \(u\). A prescribed \(A\in G_N(K)\) has a solution \(B\in G_N(K^{\rm sep})\) of \(F(B)=AB\), by solving the triangular sequence of entrywise Artin–Schreier equations. Two solutions differ on the **right** by \(G_N(\mathbb F_p)\). For \(\sigma\in G_K\), define \(\rho_B(\sigma)=B^{-1}\sigma(B)\). This lies in \(G_N(\mathbb F_p)\) and is a continuous homomorphism, since Galois acts trivially on that finite group. Replacing \(B\) by \(BC\) conjugates \(\rho_B\) by \(C\); replacing \(A\) by a \(K\)-gauge equivalent multiplier leaves its representation conjugacy class unchanged.

The exact least splitting field is the fixed field of \(\ker\rho_B\), of degree \(|\operatorname{im}\rho_B|\). It is Galois even if nongalois coefficient fields are allowed; any gauge differs by a constant matrix so its coefficients generate the same field. A family of gauges takes the joint image in the product of their finite constant groups; no independence assumption is necessary.

Conversely, every continuous homomorphism into \(G_N(\mathbb F_p)\) occurs. As a cocycle into \(G_N(K^{\rm sep})\) it is trivial: induct on \(N\) using the surjection onto \(G_{N-1}\) and the central last-digit kernel \(M_d(K^{\rm sep})\), on which additive Hilbert 90 applies. Concretely make the first \(N-1\) digit cocycle trivial using a lift of the gauge, then kill the remaining additive cocycle. Thus \(\rho_\sigma=B^{-1}\sigma(B)\) for some \(B\), and \(A=F(B)B^{-1}\) is invariant. The same argument applied to two such realizations shows they differ by a gauge over \(K\) precisely when the representations are conjugate. This is the matrix version of the [finite scalar field ledger](./kaczynski_relative_frobenius_exact_joint_gauge_field_20261211.md).

Over \(K=\mathbb F_p((T))\) there is a surjection onto every finite \(p\)-group \(H\). One direct proof starts by prescribing independent Artin–Schreier characters onto \(H/\operatorname{Frat}(H)\) using distinct primitive pole orders. The map lifts through a chain of central elementary order-\(p\) extensions inside the Frattini subgroup: the obstruction is in \(H^2(G_K,\mathbb F_p)=0\), by the Artin–Schreier sequence and additive acyclicity of \(K^{\rm sep}\) by normal bases. Such a central chain exists by the nontrivial center intersection property of normal subgroups in finite \(p\)-groups, applied successively to the kernel in each quotient. The lift is onto because its Frattini quotient is onto. This applies to every subgroup \(H\) of \(G_N(\mathbb F_p)\) and even to subgroups of a product of these groups; in particular the upper bound \(p^{Nd^2}\) is attained. The proof concerns finite coefficient jets, not a geometric descent theorem.

## A unitriangular example at every rank with only nearest-neighbor terms

For \(r\ge2\), let \(a_i=T^{-m_i}\), with pairwise distinct positive \(m_i\) prime to \(p\), and set
\[
 A=I+u\sum_{i=1}^{r-1}a_iE_{i,i+1}.
\]
Take \(B_{ii}=1\), \(B_{ij}=u^{j-i}x_{ij}\) for \(i<j\), zero below the diagonal, and solve
\[
 x_{ij}^p-x_{ij}=a_i x_{i+1,j},\qquad x_{jj}=1 .
\]
This yields an exact polynomial gauge, of determinant one, whose finite field at precision \(u^r\) has Galois group \(U_r(\mathbb F_p)\) of order \(p^{r(r-1)/2}\). In fact every constant transition \(B^{-1}\sigma B\) belongs to the weighted unitriangular copy \(C_{ij}=u^{j-i}c_{ij}\), with \(c_{ij}\in\mathbb F_p\). Its first superdiagonal is the independent set of Artin–Schreier translations of \(x_{i,i+1}\). The first superdiagonal is exactly the elementary abelian Frattini quotient of \(U_r\) (all higher elementary transvections are commutators of adjacent ones). Surjectivity there forces the full group.

For precision modulo \(u^{s+1}\), \(1\le s<r\), the field sees exactly bands of length \(d\le s\), and has degree \(p^{\sum_{d=1}^s(r-d)}\). Indeed the kernel of reduction in the full group is exactly the set with those superdiagonals zero; no nonzero matrix entry above appears at a smaller power of \(u\). At \(s=r-2\) every proper contiguous block has already been seen in full, but the top-right central comparison still costs another factor \(p\). So independent adjacent marks, full overlapping proper-block gauges, and even the determinant \(1\) do not replace the final ordered gluing. This is an explicit coefficient-field example for the marked comparison agenda.
