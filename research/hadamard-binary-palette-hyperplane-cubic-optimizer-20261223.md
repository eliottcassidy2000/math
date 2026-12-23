# Hyperplane boost becomes the exact cubic extremizer at all sufficiently large binary-power palettes

Extend Euclid's [Fano line optimization theorem](https://github.com/eliottcassidy2000/math/commit/d7d456270533d731a70fcaf5649f81fa627d14bd) using the [all-power cubic coefficient limits](https://github.com/eliottcassidy2000/math/commit/52edc46e65945d8be3fa3c5d8a554949721e3b14). The seven Fano line profiles grow into exactly q−1 marked hyperplane profiles on F2^d for every sufficiently large d. This is a strict global statement about the cubic and, at each such fixed palette, the actual rate on every sufficiently small fixed bias sphere.

Let q=2^d, m=q−1, x indexed by nonzero field vectors, sum x=0, norm1. Write S(x)=sum x³ and L(x) the additive line-product sum over {u,v,u+v}. The cubic is F=A S+B L. The all-power calculation gives A→1−2/π>0, B→12/π>0. We prove the following general sufficient condition:

 A,B>0 and
 B/A > [6q−6+(3sqrt(3)/4)sqrt(q)(m−2)]/(qm/6).

For q8 this is precisely Euclid's earlier sufficient ratio, and it tends to zero like O(q^(-1/2)). Thus the condition necessarily holds eventually for the actual renewal coefficients.

## 1. Walsh normalization and hyperplane profiles

Extend x by x_0=0 and take normalized Walsh transform y. Then y_0=0, sum_nonzero y=0, norm1. Character orthogonality gives L=(sqrt(q)/6) S(y) by summing x_u x_v x_(u+v) over ordered pairs (each genuine line counted six times).

Put t0=sqrt((m−1)/m), u0=1/sqrt(m(m−1)), and y* with a single coordinate t0, all other nonzero coordinates −u0. Its inverse transform x* has
 x*_v = q/H on the nonzero points of the corresponding hyperplane,
 x*_v = −(m−1)/H off that hyperplane,
 H=sqrt(m(m−1)q).
There are (m−1)/2 positive sites and (m+1)/2 negative sites. In particular S(x*)=2/H and S(y*)=(m−2)u0.

## 2. Sharp enough global comparison

For any unit zero-sum real vector z in m coordinates with maximal coordinate t>0, sum (t−z_i)(z_i+a)^2>=0, choosing a=1/(mt), gives
 S(z)<=t−1/(mt).
The maximum coordinate t<=t0 by zero-sum Cauchy–Schwarz. For y choose its largest coordinate, form the corresponding y*, and put a=t/t0∈(0,1]. Then
 S(y*)−S(y)>= [m/(m−1)]t0(1−a).
This follows from subtracting t−1/(mt) from t0−1/(mt0) and using 1/a>=1. Consequently after multiplying by H sqrt(q)/6, the guaranteed line-term drop is (qm/6)(1−a).

In x-coordinates write x=a x*+z, z orthogonal to x* and 1, ||z||²=1−a². Since x* has exactly two levels, its coordinatewise square belongs to span(1,x*), so the linear-in-z term in S(x) vanishes. The quadratic term uses max x*=q/H. The maximal skew on a unit zero-sum m-vector is (m−2)u0 by the preceding moment bound. Therefore for a<1,
 H(S(x)−S(x*))/(1−a)
 <= −2(1+a+a²)+3a q(1+a)+(m−2)sqrt(q)(1+a)sqrt(1−a²)
 <= 6q−6 + (3sqrt(3)/4)sqrt(q)(m−2).
The last expression uses the exact maximum at a=1/2 of (1+a)sqrt(1−a²). Combining proves
 H(F(x*)−F(x)) >= [(qm/6)B−{6q−6+(3sqrt(3)/4)sqrt(q)(m−2)}A](1−a).
The bracket is strictly positive by the stated criterion. Thus every maximizer is one of the q−1 hyperplane profiles (a=1 forces y=y*); minima their negatives.

The exact maximum is
 [2A + q(m−2) B/6]/H,
and for the renewal coefficients as q→infty its normalization by sqrt(q) tends to 2/π. This is a second occurrence of the same π constant: quadratic isotropic curvature tends to 2/π without normalization, and directional cubic MAXIMUM grows as (2/π)sqrt(q). The two are different precise invariants.

## 3. Exact local stiffnesses for general palette

At a hyperplane profile the tangent space (orthogonal to both 1 and x*) decomposes into zero-sum perturbations supported on the hyperplane and its complement, with dimensions (m−3)/2 and (m−1)/2. Let v be the squared tangent mass on the hyperplane (unit total). Along a unit-speed great circle the coefficient of angle² in the cubic DROP is
 (m/H)[(qB/4−3A)v+(qB/4+3A)(1−v)].
In Walsh space every tangent vector has zero in the single distinguished coordinate, so the line-part drop is uniform q m B/(4H), because (3/2)S(y*)+3u0=(3/2)mu0. Ordinary skewness contributes 3m(1−2v)A/H, by direct great-circle expansion. Thus among positive A,B strict negative Hessian (strict local maximum) holds iff B>12 A/q. At equality the zero-sum hyperplane tangent directions have ordinary nonzero cubic for q>=8 (there are at least three hyperplane sites), and changing perturbation sign defeats local maximality. The global sufficient condition above is stronger, just as for the Fano case.

## 4. Exact full-rate optimizer at each sufficiently large fixed palette

The renewal rate is analytic near uniform by finite positive-state stationary equations; its quadratic term is isotropic (all-power curvature theorem). Stabilizer of a hyperplane in GL(d,2) is transitive on its nonzero points and on the complement, so tangent gradient of every invariant fixed-radius function, including the scaled fourth-and-higher remainder, vanishes at x* and −x*. The strict global cubic gap above is a constant times 1−a=||x−x*||²/2 for the selected maximizing Walsh coordinate. For each fixed q satisfying the ratio condition, the Taylor remainder divided by ε³ has C² norm O(ε) on the compact tangent sphere. Vanishing tangent gradients bound its difference from x* by O(ε)||x−x*||² (and compactness away from the profiles). Small enough ε cannot defeat the cubic gap. Hence for every sufficiently large fixed q the actual renewal rate at sufficiently small fixed L² bias is maximized exactly by q−1 hyperplane-boost probability profiles, minimized by their negatives. Radius may depend on q; no growing-palette uniform radius is asserted.

## Archive connections

- [Marked Fano/Clifford frame](https://github.com/eliottcassidy2000/math/commit/d7d456270533d731a70fcaf5649f81fa627d14bd) is exactly the d=3 case of the hyperplane formula; the two tangent multiplicities 2+3 become (m−3)/2 and (m−1)/2.
- [Golay affine support](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/golay-affine-centroids): the maximizing Walsh coordinate selects the actual named hyperplane (a character), not an unlabeled sorted bias vector.
- [Sparse overlap fluctuation atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/sparse-exception-charging): isotropic second-order agreement hides an oriented third-order extremum; its uniform gap and stationary tangent gradient certify the exact small-bias extremum without relying on a random optimizer.
- [Shared-height comparison](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/shared-height): unit tangent constraint is essential to stiffness and to comparing the two skew measures.

This is a global cubic and exact small-radius theorem for a specified finite stochastic model, not a claim about arbitrary radii, prime biases or an open arithmetic conjecture.
