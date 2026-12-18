# Factor the all-subchart interpolation obstruction by residue clusters

The [rectangular Smith theorem for all fixed-size subcharts](https://github.com/eliottcassidy2000/math/blob/d9ecd98803f8524621ec9af34cc6db71e990fc81/research/absolute-shtuka-all-subcharts-top-coefficients-rectangular-smith.md) can be applied independently on the only clusters where a local obstruction can live. This is a local interpolation calculation, not a global shtuka construction.

Over a DVR R fix distinct addresses A, and let O_b(A) be the quotient between reports that interpolate integrally on every b-site subset and those that interpolate everywhere. Write A=⊔_r A_r for fibers modulo the uniformizer and n_r=|A_r|. Then there is a natural identification

    O_b(A) = ⊕_r O_min(b,n_r)(A_r),

with O_n(A')=0 when n=|A'|. In particular the exact obstruction can be computed by keeping at most Σ_r max(0,n_r−b) coefficient slots rather than n−b. Its local clearing exponent is the **maximum** of the surviving cluster exponents, not their sum. Thus for integer addresses a prime p can enter the universal clearing multiplier **if and only if** some residue class contains more than b addresses.

## Proof

Every two addresses in distinct fibers differ by a unit. Therefore the products of root factors across the fibers are comaximal in R[T] (their resultants are units, or multiply the elementary comaximal differences). Apply the ordinary polynomial CRT to a marked subset: integral interpolation there is equivalent to separate integral interpolation on its intersections with the fibers. This also holds for the full marked set.

If a report passes all b-site charts then each subset of size min(b,n_r) in A_r can be extended to a b-site chart, so it passes the corresponding local tests. Conversely a report passing each such fiber test passes any subset with smaller intersection by restriction, and then glues across the fibers by CRT. This identifies the full report lattices separately before taking the quotient. The least multiplier is the order of the report's class, so the local exponent is the maximum of its constituent orders' exponents. Only the final polynomial in the original coordinate is used for the same-lift height bound.

For necessity in the claimed prime support, let a fiber have more than b sites. Choose b+1 of them and prescribe on the **whole** fiber the values of

    F(T) = π^(-1) ∏_(j=0)^(b−1)(T−a_j),

for any chosen b sites a_j in that fiber. Every b-site remainder of F is integral: the two monic degree-b products have the same reduction (T−r)^b, so the primitive difference is divisible by π. All values are integral by the same condition. But the degree-b polynomial on the full fiber is not integral. Its class has order π and extending the reports by zero on all other fibers gives a global witness. For Z rather than R, CRT across the finitely many relevant primes may be implemented on the finite direct sum of the local obstruction groups; it is not necessary to choose unrelated archimedean lifts.

## A sharp read-compression example

Take A=(0,4,8,1,5,9) over ℤ₂ and b=2. Each residue fiber has three sites, so each contributes exactly one coordinate by the [one-puncture theorem](https://github.com/eliottcassidy2000/math/blob/f701d4dec37bb266ae91f44b38ab2e7ac75c93b3/research/absolute-shtuka-all-punctures-one-hidden-integral-mark.md). The exact group is ℤ/4 ⊕ ℤ/4, with only two slots instead of four. The two hidden directions may be observed separately despite the many cross-fiber pairs, which impose no local condition.

If the fibers are those of a semilinear coefficient Frobenius on named addresses, the decomposition is equivariant: it permutes the fibers and transports each local quotient. This is a local justification for discarding empty or below-budget fibers, not a proof that independently chosen integral polynomial lifts descend globally.
