# Nonabelian Frobenius lanes: a sharp two-lane rationality test for S_n

Source: [Riemann's abelian-lane criterion](https://github.com/eliottcassidy2000/math/blob/e2475c751313b4859c37123e7edc38e1db686234/research/riemann-bsd-rationality-from-abelian-prime-lanes.md), [Chapter 15 local-degree rationality](https://github.com/openai/math/blob/82134501e62799757b9ca899d24403885c3dd1bf/preprints/The-rank-conjecture-of-Birch-and-Swinnerton-Dyer-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L61470-L61530). The finite group lemma below explains what changes when the lane field becomes nonabelian.

## Exact orbit quotient formula

Let K=Q(α), L/Q finite Galois, B=K∩L, Q=Gal(L/Q), and choose a common Galois overfield M. Put G=Gal(M/Q), N=Gal(M/L), H=Gal(M/K). The permutation set X=G/H describes conjugate coordinates. For a Frobenius conjugacy class C of Q, the conditional average of the degree-one sector fraction u(p)=#{degree-one sectors}/[K:Q] is

    E[u | C] = (1/[K:B]) · fix_(Q/J)(g)/[Q:J],
    g ∈ C, J=HN/N=Gal(L/B).

Here the average is conditional within this lane, with reciprocal-prime weights (or log(p)/p weights). By Chebotarev and partial summation it equals the coset average of the fixed-point fraction in G; conjugacy invariance permits taking one coset above g. Averaging over N is projection onto the N-invariants of the permutation representation. Equivalently each N-orbit fixed by g contributes exactly one mean fixed point, since N is transitive on that orbit. The orbits are G/HN, equally sized [K:B]. This proves the formula, generalizing the abelian all-or-nothing answer to an actual permutation character on the intersection field.

## A two-lane theorem for every symmetric group

Let the marked quotient Gal(L/Q)≅S_n, n≥2, have lanes T (transpositions) and C (n-cycles) in the same chosen natural permutation representation. Then for every *nonrational* coordinate,

    E[u | T] + E[u | C] ≤ 1.

Thus if two certified prime-field kernel fractions, counted as zero on missing reports, have combined **equally lane-weighted average strictly above 1/2**, then K=Q. This is true even if the two observed lanes have very unequal prime densities.

Proof. If [K:B]≥2, each mean is at most 1/2 by the orbit quotient formula. Otherwise K⊂L. We must prove for every proper subgroup J<S_n that

    |J∩T|/|T| + |J∩C|/|C| ≤1.

(The fixed-point fraction on S_n/J is exactly the indicated class proportion.) If either intersection is empty this is immediate. Otherwise J contains an n-cycle, so is transitive on the natural n vertices, and it contains a transposition. Form the graph whose edges are exactly the transpositions belonging to J. Conjugation by J preserves this graph. Its connected components have equal size b≥2 because J is transitive. A connected transposition graph generates all S_n, which is impossible for proper J. Hence there are a≥2 components of equal size b, n=ab, and J preserves that block system.

The transposition proportion is at most (b−1)/(n−1)<1/2. Every n-cycle preserves exactly one partition into a blocks of size b: identify the cycle with Z/nZ, where an invariant block system is the set of cosets of its unique subgroup of size b. All equal-size block systems are conjugate under S_n. Thus the n-cycle proportion preserving any one fixed system is exactly

    1/P(a,b),   P(a,b)=n!/(a!(b!)^a).

For nontrivial a,b≥2, P(a,b)≥3 (choose two blocks and exchange one of two distinct pairs of vertices to obtain three distinct partitions). The n-cycle proportion of J is therefore ≤1/3. The sum is strictly less than 5/6 in this remaining case. This proves the inequality.

The threshold is sharp: take any quadratic coordinate field K linearly disjoint from L (only finitely many quadratic fields are contained in L). The orbit quotient formula gives 1/2 in *both* named lanes. It is enough to choose a single prime outside the finite ramification set of L and use its square root. For odd n the sign quadratic inside L also attains total one, with means (0,1).

## Why the label matters, and why generating labels alone fail

For prime n, a proper J cannot intersect both T and C: the transposition graph has equal component sizes, and n has no nontrivial divisor. Hence if K⊂L already, any strictly positive mass on both lanes forces rationality. In composite n the precise obstruction is an equal-block system; the transposition proportion is bounded by (b−1)/(n−1), and the n-cycle proportion by its reciprocal partition count. This is a recursive group geometry, not merely a coincidence of the class labels.

In contrast, the full set of transpositions generates S_n, yet for K fixed by a natural point stabilizer S_{n−1} the transposition sector average is (n−2)/n. It exceeds 1/2 when n≥5. So the abelian statement "every named generating lane passes above 1/2" does NOT extend unchanged to arbitrary nonabelian lane fields. This is a concrete reason to test two heterogeneous structural perspectives rather than many copies of the first.

At n=6 the named natural permutation representation matters: an outer automorphism changes the transposition class into the triple-transposition class. If both lanes and the coordinate representation are transported together the theorem remains invariant, but an anonymous size-six label is not enough to select the intended class.

## Archive dictionary and scope

- [S6 outer automorphism register](https://github.com/eliottcassidy2000/math/commit/0d919480abfd936f883f5788c0590ccafc65985d) and [Petersen pentads](https://github.com/eliottcassidy2000/math/commit/7a99354dd21cbecfd9e4d40ed07bf1dc9d71597f): labelled perspectives matter even at fixed abstract group.
- [Abelian elliptic trace binary stabilizers](https://github.com/eliottcassidy2000/math/blob/e6b7aade723f12e8645337e671cfcc4d9fec81a3/research/riemann-abelian-elliptic-trace-binary-stabilizers.md): the conditional average is a quotient fixed-point character, not a scalar trace identity.
- [Marked double-coset joint sectors](https://github.com/eliottcassidy2000/math/blob/7efcf390dce1c05fd2a20c87e8178b2878dba898/research/gauss-bsd-rationality-named-sector-double-coset.md): both results require the same named field or compositum, not arbitrary multiplication of pencil marginals.

The finite group result and its classical Chebotarev interpretation are unconditional. As with the original rationality calculation, using it inside BSD requires a fixed algebraic coordinate and its valid local kernel-sector comparison in these lanes. It supplies neither that comparison nor the support point.
