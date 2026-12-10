# The exact two-factor certificate for odd-rank pair repair

Let \(r=2d+1\ge3\), \(c=d+1\), and let \(D=L^\perp\) have dimension \(c\) in the alternating forms on \(V=E\oplus ke_0\), \(k=\mathbf F_p\). This refines the generic one-line repair at the first failing codimension by giving its two *separate finite-field failure tests*. Fix the two allowed axes \(v_1,v_2\), and add just \(v_1+\lambda v_2\) with \(\lambda\in k^\times\). Write \(a_{ij}\in D^*\) for the evaluations on \(v_i,v_j\), taking \(v_0=e_0\).

Define two square linear maps from these labels:

- \(J:D\oplus D\to V^*\), \((x,y)\mapsto X_1(x)+X_2(y)\), where \(X_i(t)=A_t(v_i,-)\) and \(A_t\) denotes the form \(t\in D\). Both dimensions are \(2c=r+1\).
- \(G\) is the labeled edge matrix obtained by merging vertices \(1,2\) in the complete commutator graph and deleting edge \(12\). On the merged graph fix the common diagonal by setting the merged vertex to zero. An edge \(ij\) evaluates the difference of the vertex variables against its original \(a_{ij}\); keep both copies of each parallel edge. Both dimensions are \(c(r-2)={r\choose2}-1\).

If **both** maps are invertible, the expanded catalog spans \(L\), for **all nonzero \(\lambda\)**. Conversely on the locus where the original star evaluations \(X_i\) and the added evaluation \(X_1+\lambda X_2\) on \(D\) are injective, the expanded catalog spans \(L\) only if both maps are invertible. The determinant of the augmented certificate is, up to a fixed orientation sign, \(\lambda^c\det J\det G\). This separates local reach from global synchronization in fixed, possibly nongeneric, data.

## Proof of the factorization

A form \(B\) in the annihilator of the expanded star span is specified by local witnesses \(t_i\in D\) with \(B(v_i,-)=X_i(t_i)\). The edge equations express skew symmetry, and the added star requires a witness \(t\in D\) with
\[
 X_1(t_1-t)+\lambda X_2(t_2-t)=0.
\]
No uniqueness is needed for the forward implication. Mod out by the constant diagonal and use variables \(x=t_1-t,\ y=t_2-t,\ z_j=t_j-t\) for \(j\ge3\). The equations on \(v_1,v_2\) in the added star imply the old edge-\(12\) equation, since \(a_{12}(x)=a_{12}(y)=0\). Remove that redundant old edge. The added block contains only \(x,y\) and is \(J\) with the second column block scaled by \(\lambda\). The remaining block on the \(z_j\), with \(x=y=0\), is precisely \(G\). The resulting square matrix is block triangular. If both factors are invertible only the diagonal witnesses survive, and hence every such \(B\) lies in \(D\). If all star evaluations are injective, every nondiagonal solution defines a form outside \(D\), proving the converse under the stated hypothesis.

## The last random power row

Suppose \(a=a_{12}\ne0\) and put \(K=\ker a\). On \(v_1,v_2\) the equations for the kernel of \(J\) force \(x,y\in K\). The remaining rows lie in \((K\oplus K)^*\). There are \(r-2\) rows from the remaining ordinary vertices and one from \(e_0\). Fix all commutator labels. A singular \(G\), a zero \(a\), or dependence among the \(r-2\) ordinary rows on \(K\oplus K\) makes the two-factor certificate fail for **every** choice of power labels. Otherwise exactly a fraction \(1-1/p\) of the power-label choices make it succeed: the last row is uniform on \((K\oplus K)^*\) and must avoid the hyperplane spanned by the ordinary rows. This gives an exact conditional probability with no independence assumption between the local ordinary rows and \(G\).

For \(r=3\), independently uniform labels on an abstract two-dimensional parameter space give exact unconditional certificate probability
\[
 (1-p^{-2})^2(1-p^{-1})^2 .
\]
Indeed \(G\) consists of the labels \(a_{13},a_{23}\) on two parallel edges; they form a basis with probability \((1-p^{-2})(1-p^{-1})\). Independently \(a_{12}\ne0\) with probability \(1-p^{-2}\); the ordinary row on \(K\oplus K\) is then nonzero because the two labels span. Use the last-row factor. This formula is for the full-rank certificate in the unconditioned label model, not a converse on the degenerate locus or an exactly uniform Grassmannian count.

## Why these tests are generically passed

For \(J\), choose \(a\ne0\) and choose the \(r-1\) ordinary-plus-power rows to form a basis on \(K\oplus K\). For \(G\), the contracted graph is \(K_{r-1}\) plus a second star at the merged vertex. The complete graph on \(2d\) vertices packs \(d\) spanning trees by [Nash-Williams's theorem](https://academic.oup.com/jlms/article-abstract/s1-36/1/445/828412); the extra star is a \((d+1)\)st tree. Give each tree a different coordinate label. This makes \(G\) invertible. These are separate nonzero determinant polynomials, so their product is nonzero and the certificate succeeds with probability \(1-O_r(p^{-1})\). Independent uniform label arrays conditioned on spanning the parameter dual give the uniform target Grassmannian. No generic passage is used in the factorization or the conditional power-row test itself.

This is an addition of one **allowed inertia line**, not a relabeling of the existing couplings. When \(r\ge5\), each original star in \(L\) has dimension at least \(r-c=d\ge2\); the two-pivot Rado argument supplies the original marks independently, and extension to a basis of \(L\) needs exactly \(\dim L\) prime sites.
