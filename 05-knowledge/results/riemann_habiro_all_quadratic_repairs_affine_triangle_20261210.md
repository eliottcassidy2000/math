# The affine-triangle obstruction and the exact quadratic repair test in every arity

**PROVED in the ordinary arithmetic restriction model.** Let \(K\) be a number field and take any nonempty finite packet of positive rational squareclasses \(\alpha_i\), each still nonzero over \(K\). For the dyadic comparison with their quadratic permutation algebras adjoined by product, the unit-fiber exponent is **three** exactly when there is a finite place \(v\) at which all \(\alpha_{i,v}\) are the same nonzero character and its square is nonzero; otherwise it is **two**. No independence, decomposition rank, or wedge-span hypothesis is needed. This concerns the arithmetic comparison, not a construction of an absolute shtuka.

The new step is to avoid claiming injectivity on the full tensor coefficient module. The square factors through the **one-copy** module \(C^*\) in cohomological degree two. Its possible localization ambiguity is an affine triangle of character lines, and even that triangle evaluates to zero on the marked class by three scalar reciprocity equations.

## 1. Put the square in the smaller module

Write \(k=\mathbb F_2\). For the finite comparison put \(C=(\bigoplus B_i)/k\), with the diagonal unit as denominator. Let \(u_i\) be the invariant vector of \(B_i\), \(z_i\) a transposed generator; \(C=U\oplus W\) as vector spaces, with \(W=\langle z_i\rangle\) and \(U=\langle u_i\rangle/(\sum_i u_i)\). The action is \(gz_i=z_i+\alpha_i(g)u_i\). Write \(\pi_i:C\to k\) for the coefficient of \(z_i\). In particular the invariant vectors \(u_i\) are not identified with one another for three or more factors.

Projection to factor \(i\) represents the finite unit-fiber map by \(\pi_i^*\alpha_i\), hence its square is the image of
\[
 x_i=\pi_i^*(\alpha_i^2)\in H^2(K,C^*)
 \quad\text{under}\quad
 (\mathrm{id}\otimes\pi_i)^*:H^2(K,C^*)\to H^2(K,(C\otimes C)^*).
\]
If the local finite square vanishes, so does \(x_{i,v}\). Indeed, when \(\alpha_{i,v}^2\ne0\), a local invariant \(c\in C\) with \(\pi_i(c)=1\) would give the invariant test tensor \(c\otimes c\) detecting the finite square. Thus \(\pi_i\) kills \(C^{G_v}\), and local Tate duality makes \(x_{i,v}=0\). At real places positivity already makes \(\alpha_i=0\).

The finite square vanishes locally precisely when a factor is split, two nonzero characters differ, or the common nonzero character has square zero. The split case is a retraction; the distinct case projects to the [two-factor local calculation](gauss_habiro_two_quadratic_repairs_local_global_20261210.md); in the equal case the common killed local character detects a nonzero square. The same lower bound works with the analytic summand by the rational comparison argument there. Projection to the finite product gives the upper bound for the joint comparison, and nonsplit global factors and the nonretracting analytic comparison rule out exponent one. The known real-place repair bounds the exponent by three. It therefore remains to show \(x_i=0\) whenever all the local squares vanish.

## 2. Locally trivial classes on one copy are affine line configurations

Let \(E\) be the elementary abelian joint Galois image. Chebotarev reduces \(\Sha^1(K,C)\) to classes inflated from \(E\) and trivial on its cyclic subgroups: on the joint splitting field a locally trivial homomorphism is zero. Inflation in degree one is injective after restriction to any decomposition image. All cyclic subgroups of \(E\) occur at unramified places.

A cyclically trivial cocycle \(f:E\to C\) takes values in \(U\), since every \(f(g)\) belongs to \((g-1)C\). Thus \(f\) is a linear map; lift it linearly to \((\lambda_j)_j:E\to k^m\), where \(\lambda_j\in E^*\). Cyclic triviality means that the coordinates of this lift with \(\alpha_j(g)=0\) are all equal: in \(U\) one may change the lift only by the all-ones vector. Equivalently,
\[
 \lambda_j+\lambda_k\in\langle\alpha_j,\alpha_k\rangle \quad(j,k).
\]
Coboundaries are precisely the lifts \(\lambda_j=\lambda+d_j\alpha_j\) for one common \(\lambda\in E^*\). Therefore a class is described by pairwise intersecting affine two-point lines \(\lambda_j+\langle\alpha_j\rangle\), and it is zero exactly when they have a common point.

Here the elementary geometric dichotomy is exact: two distinct meeting lines have the form \(\{P,A\},\{P,B\}\). If there is no common point a third must be \(\{A,B\}\). Every line meeting this triangle in all three sides is one of its three sides, so the only exceptional set of directions is \(\{a,b,a+b\}\) and the joint character rank must be two. Repeated directions cannot change this, because parallel intersecting lines are identical. In that case there is one nonzero cyclically trivial class: translating a triangle in its affine plane interchanges the four possible missing vertices. If some decomposition image equals \(E\), restriction kills even that class. Consequently \(\Sha^1(K,C)\) is zero except for the packet with all three nonzero rank-two directions and only cyclic decomposition images, in which case it has order two. On the older [Collatz–Moore transport route](https://github.com/eliottcassidy2000/math/commit/a92ac50f9287d01c96fc3a87594e4167f62c11cb) an apparent cycle had to retain its marked datum before comparison; here the concrete three-cycle is a triangle of affine lines, and its missing fourth point is the obstruction to replacing local primitives by one global primitive. There is no inference from graph geometry to Galois cohomology.

## 3. The exceptional triangle pairs to zero with the marked square

Use the [Poitou–Tate pairing](https://math.stanford.edu/~conrad/BSDseminar/refs/MilneADT.pdf) between \(\Sha^1(K,C)\) and \(\Sha^2(K,C^*)\). Outside the exceptional case the latter vanishes. In that case take any representing \(f\) as above, and for each cyclic decomposition image \(H\subset E\) choose a single \(t_H\in C\) with \(f|_H=dt_H\); this supplies the local primitive at every place with that same image. In the cochain pairing with \(x_i\) the global product cochain is identically zero, because \(\pi_i(f)=0\). The pairing is thus the sum of local terms
\[
 \sum_{H}\pi_i(t_H)\sum_{v:H_v=H}\operatorname{inv}_v(\alpha_i^2).
\]
This is the usual local-primitive formula, applied to the scalar cocycle representing \(\alpha_i^2\) pushed through \(\pi_i^*\); the global null-cochain is zero.

For a nonzero ray \(H\), let \(b_H,c_H\) be the two distinct marked directions that are nontrivial on \(H\). Their product \(b_H\cup c_H\) is locally zero away from that ray, because at least one vanishes on any other cyclic image. At places on that ray, if \(\alpha_i|_H\ne0\), the cup is exactly \(\alpha_i^2\) locally. The ray sum above is therefore zero by scalar Brauer reciprocity; if \(\alpha_i|_H=0\) it is already zero place by place. The zero ray contributes nothing. Perfectness gives \(x_i=0\), proving the result. This completes the dependent case beyond the [independent-family tensor proof](gauss_habiro_independent_quadratic_repairs_no_sha_20261210.md); it does not assert that the full tensor localization kernel always vanishes.

## Two separating controls over the rationals

* **The one-copy exceptional group really occurs.** Take \(17,137,17\cdot137\), the rank-two shadow of the independent-family example. At \(17,137\) the other prime is a local square by quadratic reciprocity, at \(2\) both primes split, and everywhere else the decomposition image is at most cyclic. With \(a,b,a+b\) the three directions, the lines with origins \(0,0,a\) are the sides \(\{0,a\},\{0,b\},\{a,b\}\). Thus \(\Sha^1(\mathbb Q,C)\cong k\), but the marked square cannot see it.
* **All three pairs can fail to repair, while the triple repairs.** Take \(A=91,\ B=231,\ C'=267\). At \(7\), \(A/7=13\) and \(B/7=33\) are nonsquare units modulo \(7\), whereas \(C'\) is a square unit. Thus \(A,B\) agree with nonzero square at \(7\). At \(2\), \(A,C'\equiv3\bmod8\) give a common nonzero square and \(B\equiv7\bmod8\) is distinct. At \(3\), \(B/3=77\) and \(C'/3=89\) are both \(2\bmod3\), and \(A\) is a square unit. Every pair therefore has exponent three. At the remaining odd ramified primes \(11,13,89\), not all three characters can agree with a nonzero square: at \(11\) only \(B\) is ramified, and at \(13,89\) the residue of \(-1\) is square. All other odd places are unramified and their unramified characters have square zero. The triple has exponent two. Moreover all three odd \(2\)-adic units are \(3\bmod4\), so each of the nine scalar cups has invariant \(1/2\) at \(2\). No odd linear combination of just those nine cups is zero: the actual tensor comparison is doing work the scalar tests cannot do.

**Next test.** For higher-degree permutation repairs try first to identify a small quotient through which the square factors; the local kernel of the full tensor can overstate the obstruction. To connect this calculation to absolute shtukas one would still need an actual functor to the appropriate comparison category retaining the local modification data.
