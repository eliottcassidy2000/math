# One marked Smith matrix computes every unramified Schur layer

2026-12-10. [Shannon's local cohomology flag](https://github.com/eliottcassidy2000/math/commit/beb504c07db2038e76a4534c87e4cb2c50b5c66a) gives exact central cyclotomic-free kernels over a fixed abelian \(K/\mathbb Q\), including wild conductors. Here is one integer matrix that computes the entire flag at once, without enumerating \(H^2(G,\mathbb Z/p^b)\) for each \(p^b\). It retains the map from the exterior square, not just the invariant factors of the ambient matrix.

Let \(G=\bigoplus_{i=1}^r C_{n_i}\), with coordinate generators \(g_i\), and \(W=\bigwedge^2 G\), with \(c_{ij}=g_i\wedge g_j\) for \(i<j\). Let \(W_D\) be the quotient of \(W\) by the images of \(\bigwedge^2 D_v\) for all finite decomposition groups \(D_v\). Only the ramified primes are needed, since any other \(D_v\) is cyclic. Choose invariant factor generators \(h_{v,k}\in I_v\) of orders \(m_{v,k}\) for each inertia subgroup. Include also the infinite order-two base decomposition group, if nontrivial, as another subgroup that must split, as in the local embedding criterion.

Start with the abelian group
\[
 A_0=\bigoplus_i \mathbb Z z_i\ \oplus\ W_D\
                   \oplus\ \bigoplus_{v,k}\mathbb Z y_{v,k}.
\]
For \(h=h_{v,k}=\sum_i a_i g_i\) with \(0\le a_i<n_i\) and \(m=m_{v,k}\), impose the row
\[
 m y_{v,k}+\sum_i\frac{m a_i}{n_i}z_i
                -\binom m2\sum_{i<j}a_i a_j c_{ij}=0.
\]
Each \(ma_i/n_i\) is an integer. Let \(A\) be the resulting group and carry along the marked map \(\omega:W\to A\) on the named commutators.

For each prime \(p\), define
\[
 d_b=\dim_{\mathbb F_p}\operatorname{im}
       \bigl(W\xrightarrow{\omega} A
                    \longrightarrow A/(pA+A[p^{\,b-1}])\bigr),\qquad b\ge1 .
\]
All optimal primary cyclic factors are given by **\(d_b-d_{b+1}\) factors of order \(p^b\)**. The full system is one ordinary integer Smith reduction, applied to the marked columns at the same time as the relation matrix. It depends only on the finite marked local subgroups.

## Why the integer rows are exact

In a class-two extension of \(G\) by an abelian central target \(M\), choose lifts \(X_i\) of \(g_i\), put \(X_i^{n_i}=z_i\) in the kernel, and record \(c_{ij}=[X_i,X_j]\). The only constraints on \(z_i\) and \(c_{ij}\) before local tests are \(\gcd(n_i,n_j)c_{ij}=0\); every such table defines a central extension. For example, use ordered words \(X_1^{a_1}\cdots X_r^{a_r}\) with a final central factor. On multiplication, the central correction consists of the ordinary wrap carries in coordinate \(i\) times \(z_i\), and the reordering term \(-\sum_{i<j}a_j b_i c_{ij}\) for two ordered words of exponents \(a,b\). The cocycle identity follows from the additive carry identity and from \(\gcd(n_i,n_j)c_{ij}=0\), which makes the reordering pairing independent of any wrap. This constructs the extension on \(G\times M\).

Taking the \(m\)-th power of the ordered lift of \(h\) yields the displayed central row without \(m y_{v,k}\). Adding the freely chosen central shift \(y_{v,k}\) changes the power by \(m y_{v,k}\). Passing from \(W\) to \(W_D\) makes the entire lifted finite decomposition group abelian. Hence an inertia splitting is exactly the ability to choose independent commuting lifts of its invariant factor generators with the specified orders. Their orders and projections give a genuine section; no further relation is missing. At infinity the splitting row is just the order-two test. Thus a homomorphism \(A\to M\) with surjection from \(W\) encodes precisely the admissible central group tables, including witnesses to the local splittings. The cited local-to-global criterion realizes each such table over \(\mathbb Q\), after the usual inertia twists; the commutator surjection ensures cyclotomic disjointness.

## Why the marked Smith matrix computes the optimum

Choose a Smith decomposition of the finitely generated abelian group \(A\). A homomorphism \(A\to\mathbb Z/p^b\), reduced modulo \(p\), can see exactly the free directions and the \(p\)-primary cyclic summands of exponent at least \(p^b\). In a summand of exponent \(p^a\) with \(a<b\), its image is divisible by \(p^{b-a}\) and therefore invisible; conversely any mod-\(p\) value on every remaining summand lifts. In coordinate-free language the available functionals are exactly the dual of \(A/(pA+A[p^{b-1}])\). Restricting to \(W\) gives the flag of dimension \(d_b\). Independent bases adapted to its nested layers give independent lifts at their largest orders, and the resulting map from \(W\) onto the product is onto by Nakayama. Conversely any such product quotient of \(W\) requires independent reductions of its cyclic character factors; the number at heights at least \(b\) is at most \(d_b\). This gives attained optimal factors.

As a small check, take \(G=C_2^2\) with all decomposition images cyclic but inertia lines \(g_1,g_2,g_1+g_2\). Then \(W_D=W=C_2c\), and the three splitting rows are \(2y_1+z_1=2y_2+z_2=2y_3+z_1+z_2-c=0\). They express the marked commutator as \(c=2(y_3-y_1-y_2)\). Its image is invisible in \(A/2A\), so the optimum is zero. If the third inertia line is dropped the marked \(c\) is a direct order-two summand and survives. The missing square bit is thus an actual failure of the marked map mod 2, not a missing exterior generator of \(A_0\).
