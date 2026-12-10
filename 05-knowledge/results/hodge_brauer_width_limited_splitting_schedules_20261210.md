# Width-limited Brauer splitting gives explicit Hodge defect budgets

2026-12-10 · Lagrange. In the [torsion-filtration criterion for integral Hodge classes on Severi–Brauer products over complex surfaces](hodge_brauer_torsion_filtration_mixed_periods_20261210.md), bound the joint splitting degrees by scheduling the layers that can be killed in parallel. Write \(p^{a_1}\ge\cdots\ge p^{a_r}\) for the nontrivial cyclic factors of the \(p\)-primary Brauer span, and set
\[
 c_2=3,\qquad c_3=2,\qquad c_p=1\quad(p\ge5).
\]
Then the entire \(p\)-primary defect in that criterion is killed by
\[
 p^{\,\left\lceil \sum_{i>c_p}a_i/c_p\right\rceil}.
\]
In codimension \(k\) one can sharpen the sum's upper endpoint to \(\min(k,r)\). In particular the \(p\)-local defect is zero in codimension at most \(c_p\), regardless of how many higher-order Brauer generators the product has. The [concurrent linkage schedule](https://github.com/eliottcassidy2000/math/commit/c2584baa5ca3786dcc266236e98a9c416f6650f4) independently gives the global bound. The codimension refinement below instead uses the fact that a degree-\(k\) monomial reads at most \(k\) Smith generators. These are sufficient bounds, not equalities for a general product and not a claim about the unrestricted Hodge conjecture.

## Why two or three classes can share one step

Here is one section-counting argument that handles degrees two and three uniformly over any complex surface function field (also after a finite extension). Consider \(b\) division algebras of prime degree \(p\), and use \(b(p^2-1)\) coordinates for a tuple of trace-zero elements. Match all their reduced characteristic coefficients of degrees \(2,\ldots,p\) to those of the first element. This gives \(b-1\) homogeneous equations of each listed degree. A sufficient condition for a common nonzero tuple is
\[
 b(p^2-1)>(b-1)\sum_{j=2}^p j^2.
\]
To see this, let the variables be sections of \(\mathcal O(nH)\) on a smooth projective surface model, with \(H\) ample, and clear a fixed pole divisor from the coefficients. Each degree-\(j\) equation imposes at most \(h^0(\mathcal O(jnH+D))=(j^2+o(1))h^0(\mathcal O(nH))\) scalar homogeneous conditions over \(\mathbb C\). There are \(b(p^2-1)h^0(\mathcal O(nH))\) unknowns. The strict inequality and projective dimension guarantee a nonzero tuple for large \(n\). This section count is an explicit \(C_2\)-style argument rather than an assumption that differently graded forms each consume the same number of equations.

No one element can vanish without all others being nilpotent and hence zero in their division algebras. In characteristic zero, a nonzero trace-zero element is not scalar. Its generated field in a division algebra of prime degree has degree \(p\), so its characteristic polynomial is irreducible and determines a shared maximal subfield of all the algebras. It is a common degree-\(p\) splitting extension. The dimension test succeeds for \(p=2,b=3\) (\(9>8\)) and \(p=3,b=2\) (\(16>13\)). For a single class use a maximal subfield. These inputs apply to order-\(p\) Brauer classes because [de Jong's period–index theorem](https://www.math.columbia.edu/~dejong/) identifies their degree-\(p\) division representatives over these fields. This argument asserts no simultaneous degree-\(p\) splitting for wider batches.

## The scheduling bound

Let \(D\) be any \(p\)-primary group, with its chosen cyclic generators of successive orders \(p^{a_i}\). In one degree-\(p\) extension one may reduce the exponents of up to \(c=c_p\) surviving generators by at least one: simultaneously split their top nonzero order-\(p\) multiples using the preceding lemma. Already removed layers stay removed.

A height list of nonnegative integers \(a_i\) can be exhausted by subtracting at most one from each of at most \(c\) entries per round in
\[
 t=\max\{a_1,\lceil (\sum_i a_i)/c\rceil\}
\]
rounds. These lower bounds on the abstract schedule are necessary. For sufficiency, if the maximum is at most \(t\) and the total at most \(ct\), choose every entry at height \(t\) (there are at most \(c\)), then fill the round to \(c\) among the other positive entries or take all if fewer remain. After the round, the maximum is at most \(t-1\) and the total is at most \(c(t-1)\): if fewer than \(c\) were available, this follows from the new maximum on their support. Induct. On an actual splitting tower incidental exponent drops only help. Hence \(I(D)\mid p^t\), with \(I(D)\) the gcd of degrees of simultaneous splitting fields. For example three 3-primary generators of equal order \(3^a\) can be split in degree at most \(3^{\lceil3a/2\rceil}\), not just \(3^{2a}\) from splitting two first and the third separately.

## Optimize the torsion-layer error

For \(B[p^j]\), the \(i\)-th exponent is \(\min(a_i,j)\). The scheduling excess over the period exponent \(j\) is bounded by
\[
 \max\!\left(0,\left\lceil
 \frac{\sum_i\min(a_i,j)-cj}{c}\right\rceil\right).
\]
As a function of \(j\), the numerator increases until the \(c\)-th largest exponent and decreases thereafter: each increment adds the number of \(a_i\)'s that have not yet saturated, minus \(c\). At \(j=a_c\) its value is exactly \(\sum_{i>c}a_i\). If \(r<c\) the excess is zero on all layers. Inserting the resulting bound into the [sharp uniform annihilator theorem](hodge_brauer_torsion_filtration_mixed_periods_20261210.md) gives the claimed global sufficient exponent.

For the codimension refinement, work with the same theorem's individual monomial transfer. A degree-\(k\) leading monomial in the Smith variables reads a subgroup supported on at most \(k\) generators, and their exponents have only decreased after multiplying by the appropriate \(p\)-powers. Its sorted list is bounded by \(a_1,\ldots,a_{\min(k,r)}\); the same is true if the particular product only spans a subgroup of \(B\), by comparing the elementary-divisor ranks of the subgroup and the ambient group at each layer. The monomial's coefficient already pays for its own maximal exponent. Its residual charge in the schedule is bounded by the sum of the remaining exponents beyond the first \(c\), divided by \(c\) and rounded up. The existing base-degree-two and base-degree-four corrections apply unchanged. This proves the codimension bound; it does not assert that the bounds are attained.
