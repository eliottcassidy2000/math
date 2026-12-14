# First separation at arbitrary arity in class-two Artin carriers

The [Burnside/alternating-group construction](https://github.com/eliottcassidy2000/math/blob/6f3fd547542ab23948959e170d3d1ee783af0f11/research/fermat_artin_transitive_unbounded_synchronous_arity_burnside_20261214.md) gives transitive finite Artin sets indistinguishable by all tuples of length less than \(r\). Here the ambient group can be a **class-two \(p\)-group** and each carrier can have only
\[
p^{r(r+3)/2-1}
\]
points, for every prime \(p\) and \(r\ge2\). This degree is optimal within the bilinear graph-stabilizer model below, not among all transitive actions. The number-field version even allows the local fields to agree at ramified primes. No construction of an absolute shtuka or canonical unframed joint Frobenius is claimed.

## One missing matrix coefficient

Let \(E=Z=\mathbf F_p^r\), with an ordered basis, and let \(\mathcal A\subset\operatorname{Hom}(E,Z)\) be the trace-zero upper-triangular matrices. Take \(f=E_{11}\). Give \(G=E\times\mathcal A\times Z\) the product
\[
(x,a,z)(y,b,w)=(x+y,a+b,z+w+ay).
\]
Bilinearity makes this associative, and commutators lie in the central last coordinate. Let \(\Gamma_t=\{(x,0,t x):x\in E\}\), for \(t=0,f\), and \(X_t=G/\Gamma_t\). In the coset coordinates \((a,z)\) of the representative \((0,a,z)\), the action is
\[
(u,b,w)\cdot(a,z)=\bigl(b+a,\ w+z-(t+b+a)u\bigr).
\]
In particular each action is transitive on \(p^{r+\dim\mathcal A}\) points. It is faithful: acting trivially forces \(b=0\) and \(a u=0\) for all \(a\in\mathcal A\), hence \(u=0\) (each coordinate can be seen by a traceless diagonal matrix for \(r\ge2\)), and then \(w=0\).

For any proper subspace \(W<E\), choose a nonzero covector \(\phi\) vanishing on \(W\). If \(i\) is its first nonzero coordinate, the rank-one matrix \(e_i\phi/\phi_i\) is upper triangular of trace one and vanishes on \(W\). Subtract it from \(f\) to obtain \(a_W\in\mathcal A\) with \(a_W|_W=f|_W\). Translation \((a,z)\mapsto(a-a_W,z)\) intertwines the two carrier actions for *all* elements whose first coordinate is in \(W\). A tuple of fewer than \(r\) elements always has such a common \(W\), so this compares the whole restricted actions, not just a list of individual fixed counts.

For the full probe take the \(r\) returns \((e_i,0,0)\), which generate \(\Gamma_0\). Their joint fixed counts are \(p^r\) on \(X_0\) (the free choice of \(z\) with \(a=0\)), and zero on \(X_f\) (since \(-f\notin\mathcal A\)). Thus the first separation is exactly \(r\). At \(p=2\), arities \(2,3,4\) use 16, 256 and 8192 points per carrier, respectively. The two-return check already uses a group of order 64 rather than the earlier 360-point carrier.

## A separate modular rank read

On the permutation space in characteristic \(p\), take the product of the \(r\) one-direction norms \(1+g_i+\cdots+g_i^{p-1}\). It is the full \(\Gamma_0\)-norm. It has rank one on each free orbit and rank zero on every other orbit: nontrivial stabilizers contribute a multiple of \(p\). In the fiber marked by \(a\), the group translates \(z\) by the image of \(a+t\), so that fiber contributes one free orbit exactly when \(a+t\) is invertible.

The difference of these norm ranks, \(X_0\) minus \(X_f\), is
\[
(-1)^r\,p^{r(r-1)/2}.
\]
The upper off-diagonal entries give the power of \(p\); for the diagonal, the difference in the counts of nonzero \(r\)-tuples summing to zero versus summing to one is \((-1)^r\). This follows by iterating the zero/nonzero sum recurrence, or by the additive-character sum \(\sum_{a\ne0}\chi(a)=-1\) for every nontrivial character. At \(p=r=2\) the norm ranks are \(2\) and \(0\), a distinct read from the fixed counts \(4\) and \(0\). This uses the same norm-as-free-orbit dictionary as the [Grassmann chart comparison](https://github.com/eliottcassidy2000/math/blob/f92e8324881fae6f5b6e227d76c78d3f08d13f3e/research/grassmann_dual_common_image_modular_norm_rank_20261214.md).

## Optimality in the bilinear graph-stabilizer model

Allow now \(\dim Z=m\), any linear \(\mathcal A\subset\operatorname{Hom}(E,Z)\), and any \(f\notin\mathcal A\), with the same group law and graph subgroups. Agreement at smaller arities forces \(f|_W\in\mathcal A|_W\) for each proper \(W\): probe the basis elements of \(\Gamma_0\) over \(W\), which have a common fixed point in \(X_0\). Conversely this condition suffices, by the intertwiner above.

In the trace pairing between \(\operatorname{Hom}(E,Z)\) and \(\operatorname{Hom}(Z,E)\), consider
\[
\mathcal D=\{L\in\mathcal A^\perp : \operatorname{tr}(Lf)=1\}.
\]
This is nonempty, of dimension \(rm-\dim\mathcal A-1\). Every \(L\in\mathcal D\) must surject onto \(E\). Otherwise put \(W=\operatorname{im}L\); if \(f-a\) vanishes on \(W\), then \((f-a)L=0\) which forces \(\operatorname{tr}(Lf)=\operatorname{tr}(La)=0\). Thus \(m\ge r\). Normalize one element of \(\mathcal D\) to \([I_r\mid0]\); the subfamily with its last \(m-r\) columns zero is an affine nonsingular square matrix space, of dimension at least \(\dim\mathcal D-r(m-r)\). By the [affine nonsingular dimension bound over any field](https://www.sciencedirect.com/science/article/pii/S0024379510006142) this dimension is at most \(r(r-1)/2\). Consequently \(\dim\mathcal A\ge r(r+1)/2-1\), and the coset size \(p^{m+\dim\mathcal A}\) is minimized by the displayed triangular choice.

## Locally isomorphic fields and what the framing adds

Use the locally cyclic form of Shafarevich's solvable inverse Galois theorem, as stated and proved in [Kim–König, Theorem 5.1](https://arxiv.org/pdf/1911.08742#page=13), to realize \(G\) as a tame \(G\)-extension \(L/\mathbf Q\) with cyclic decomposition groups. The fields \(L^{\Gamma_0},L^{\Gamma_f}\) are not isomorphic: the actions are faithful, so \(L\) is their common normal closure, and the subgroups are not conjugate by the full-probe count. For every rational place \(v\), the decomposition group has cyclic image in \(E\) and rank at most one. The two restricted coset sets are isomorphic. Decomposing their orbits gives the same completion factors over \(\mathbf Q_v\): for a chosen place of \(L\) the factor belonging to an orbit is the corresponding stabilizer's fixed field in that completion. Hence these fields have identical local algebras even at ramified places. Chebotarev gives good primes with each required Frobenius conjugacy class; actual simultaneous return operators still require selected lifts to places of \(L\).

The [marked binary matrix atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) warns against dropping the ordering/marks on the triangle halves. Here the ordered triangular half is literal: the first nonzero coordinate of the omitted covector selects the rank-one correction, and the diagonal trace is the obstruction that remains when no coordinate can be omitted.
