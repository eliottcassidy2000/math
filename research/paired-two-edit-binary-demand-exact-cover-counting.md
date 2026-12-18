# Count paired two-edit cover fibers at binary demand

The [bounded-treewidth decision algorithm](https://github.com/eliottcassidy2000/abstract-structures/blob/1aeec6663ae310b1165eee1e6d14f9890b2c8b25/abstract-concepts/two-edit-binary-demand-bounded-treewidth.md) reduces a large demand to a small residue representative. Such a reduction does not preserve the number of covers. Here is an exact counting algorithm for **paired swaps**, on possibly unbalanced shores and components, with optional one- or two-slot deletion supports (these need not be paired). Given a bounded-width constraint decomposition, binary demand k, and fixed or polynomially bounded excess D, the number of multiplicity vectors of total cost exactly 2k+D is computable in polynomial bit time for fixed width.

The key is a polynomial-degree rational denominator determined by the two shore sizes of each *free swap component*. It replaces any assumption that the counts themselves become periodic.

## Normalize the finite profile and keep all component shifts

Choose nonnegative shore slacks a,b with a+b=D, so the X and Y totals are k+a and k+b. Each paired swap imposes −b≤x−y≤a, so along each swap edge the absolute difference is at most D. A vertex touched by a deletion has weight at most D, since one- and two-slot deletions bound a sum of nonnegative weights by a or b. A swap component containing such a vertex has all weights O(Dn), where n is the total probe count; keep it literally fixed in its finite profile. In any other swap component, subtract its minimum weight. The resulting normalized profile also has weights O(Dn), and all common integer shifts t_i≥0 are possible again. Addition-only supports impose no additional constraints. Thus the profiles are finite, with X total A and Y total B each O(Dn²), and the original weights are in bijection with a profile and a vector of common shifts. Isolated vertices are components of size one.

Let p_i,q_i be the number of X,Y vertices in each free component. To meet the two shore totals the shifts must obey
```
Σ_i (q_i−p_i)t_i = b−a + A−B,
k = A−a + Σ_i p_i t_i.
```
This is the only coupling among the shifts; a fixed phase representative of k would lose its number of solutions.

## A common small denominator for all profiles

For one profile homogenize the first equation by an extra nonnegative variable t_0 with coefficient −(b−a+A−B), and use the slice t_0=1. On this rational nonnegative cone, the extreme rays have support size at most two: they are zero-charge singletons or a pair of coordinates with opposite nonzero charges in the primitive balancing ratio. Indeed these rays generate the cone by repeatedly canceling some positive coordinate against a negative one, then using zero-charge coordinates. A ray that has t_0=0 depends only on the free component shore sizes. Its grade ℓ=Σp_i t_i is a positive integer O(n²), since the primitive ratio uses charges of absolute value at most n. There are O(n²) such rays. Let
```
Q(z)=∏_(rays with t_0=0) (1−z^ℓ)
```
including repeated grades, so deg Q=O(n⁴).

For completeness, triangulate the cone using only its extreme rays, for example by intersecting with the positive total-coordinate hyperplane and triangulating that polytope using its vertices. This is only for proving a degree bound; no triangulation needs to be computed. Use inclusion–exclusion over simplicial cones, whose nonempty intersections are common faces. For a simplicial cone every lattice point has a unique decomposition into nonnegative integer ray multiples and a lattice point of the half-open fundamental parallelepiped in its real span. Therefore its series in z (grade) and u (coordinate t_0) has product denominator, one factor per ray, and a bounded-degree numerator. All grades of rays, including those with t_0>0, are O((D+1)n³) because the homogenizing charge is O((D+1)n²). Thus numerator grades are O((D+1)n⁴), even before extracting u¹. A ray with positive t_0 supplies at most one copy to [u¹], so extracting it leaves denominator dividing Q and increases the grade bound by at most one ray grade. This argument also handles all-zero charges or a cone with no valid t_0=1 point.

Summing over all profiles and all a+b=D changes no denominator. Shift each grade by D+A−a≥0 so the resulting series uses z^(k+D); coefficients at negative k are auxiliary and harmless. Multiplying by Q therefore gives a polynomial of degree O((D+1)n⁴). This bound uses no claim about the period of the cover count.

## Compute coefficients, not profiles

Use the known denominator Q and compute only the first O((D+1)n⁴) coefficients by a direct counting bag DP, with separate forgotten X and Y totals and each live vertex weight bounded by the given small totals. A swap gives its two-slot difference interval; a deletion gives its one- or two-slot upper bound. Each bag state records multiplicities, so introduce, forget and join count each vector once. For the finitely many auxiliary k<0 use the same X,Y totals k+a,k+b, discarding negative totals. Multiplying this prefix by Q recovers the entire numerator by its degree bound.

For the requested binary k, use the constant-coefficient recurrence with denominator Q(0)=1 and fast polynomial reduction of the exponent. All arithmetic may be performed modulo 2^M with M greater than n log₂(k+D+1)+1, since the nonnegative answer is at most (k+D+1)^n for k≥0. This suffices for exact recovery and avoids any assumption about intermediate integer sizes. The DP, degree bound and recurrence give polynomial bit complexity for fixed width and polynomial D.

For balanced components the charge is zero component by component, so the denominator reduces to ∏_i(1−z^(p_i)), agreeing at D=1 with the [matched vertex-deletion filter count](https://github.com/eliottcassidy2000/math/blob/f86aaf2ec2a57e9a61c7c65bbcf9f5986a3392f9/research/singleton-paired-exchange-one-read-cover-fibers.md). The result does not extend by this proof to unpaired swaps: a one-sided comparison does not bound a component's range after normalization. It counts covers of the abstract repeatable verifier, not fixed Rule 30 offset sets.
