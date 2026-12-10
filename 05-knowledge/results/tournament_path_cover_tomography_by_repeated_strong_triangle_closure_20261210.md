# Recover every path-cover count from a short sequence of strong triangle closures

December 10, 2026. The [directed triangle operator](tournament_directed_triangle_substitution_path_cover_operator_and_motzkin_20261210.md) is not only a way to generate counts. It gives an exact inverse test: a finite ladder of ordinary Hamiltonian-path counts recovers every path-cover count of the initial block, even though a single ordinary count need not.

Let \(B\) be a nonempty tournament of known size \(n\), and put \(F_B(m)=F_m(B)\), the number of covers by \(m\) ordered path slots allowing empty slots. As in [Grinberg–Stanley's Rédei–Berge power-sum expansion](https://arxiv.org/abs/2307.05569), its specialization to \(m\) equal unit variables is
\[
 F_B(m)=\sum_{\mathcal P}2^{|\mathcal P|}m^{\,n-\sum_{C\in\mathcal P}(|C|-1)},
\]
where \(\mathcal P\) runs over packings of vertex-disjoint directed odd cycles of length at least three. Directly, color each path slot by its slot index, apply the odd-cycle path expansion separately in each color, and sum over colors: an entire packed cycle has one color, and every unoccupied vertex can choose one independently. In particular \(F_B\) has degree \(n\), leading coefficient 1, constant zero, and parity \(n\bmod2\).

Write \(T(B)\) for the strong directed-triangle closure \(B\to x\to y\to B\). Let \(d=\lfloor(n-1)/2\rfloor\). Then
\[
 \boxed{\ H(B),\ H(T(B)),\ldots,H(T^d(B))
          \quad\text{determine the whole polynomial }F_B.\ }
\]
The highest-degree coefficient is already known, so for \(d\ge1\) one may omit the final probe \(H(T^d(B))\) if the size \(n\) is given. In particular if two size-\(n\) tournament blocks pass this ladder of Hamiltonian comparisons, their entire ordered and unordered path-cover profiles and odd-cycle *contraction-weight* profiles agree. This does not recover the individual packings or force isomorphism.

## Two tridiagonal coordinate systems

The operator is \((\mathcal L f)(m)=m(f(m+1)+mf(m)-f(m-1))\), and the observed count at step \(k\) is \((\mathcal L^k F_B)(1)\). If \(n\) is odd write \(F_B=\sum_{j=0}^d c_j p_j\), where \(p_j(m)=m\prod_{i=1}^j(m^2-i^2)\). The earlier calculation gives
\[
 \mathcal Lp_j=p_{j+1}+(j^2+6j+3)p_j+2j^2(2j+1)p_{j-1}.
\]
If \(n\) is even use \(q_j=mp_j\), \(0\le j\le d\). Then
\[
 \mathcal Lq_j=q_{j+1}+(j^2+6j+5)q_j+
                  2j(j+1)(2j+1)q_{j-1}.
\]
For the second formula, \(p_j(m+1)+p_j(m-1)=2(m^2+j(j+1))p_{j-1}(m)\) and the corresponding difference is \(2(2j+1)m p_{j-1}(m)\). Apply the operator to \(mp_j\) and use \(m^2q_{j-1}=q_j+j^2q_{j-1}\). The \(j=0\) identity follows directly from \(\mathcal L(m^2)=m^4+4m^2\).

In either parity, evaluation at 1 reads only the zeroth coordinate. A basis vector at index \(j\) cannot reach zero in fewer than \(j\) steps, and at exactly \(j\) steps there is just one descent chain. Its weight is the product of the nonzero downward coefficients \(b_i\) at \(i=j,\ldots,1\). Therefore the observation matrix is triangular with diagonal \(1,b_1,b_1b_2,\ldots\); its inverse reads the coefficients in order by division by those products. Each basis polynomial is monic, so \(c_d=1\) when \(n\) is given, proving the shorter claim as well.

## Example: regular size seven

In [the regular size-seven cover identity](https://app.slack.com/archives/C0CR5PHT4LR/p1796880649128969), all cover orders except the Hamiltonian one are fixed. Thus two such blocks \(B,C\) have \(F_B(m)-F_C(m)=m(H(B)-H(C))\): a one-path cover occupies any one of the \(m\) slots. Every further repeated closure transfers that difference by a universal known factor,
\[
 H(T^k(B))-H(T^k(C))=h_k\,(H(B)-H(C)),
\]
where \(h_k=1,3,15,123,\ldots\) is the single-vertex Motzkin sequence. The order-seven trade loses no additional hidden cover coordinate under iteration. For arbitrary blocks the full ladder can recover the additional coordinates when they exist.
