# Level five: the cusp icosahedron is a labeled tournament edit graph

## Exact identification, not a census coincidence

Take the circulant tournament R on F5 with arc differences 1 and 2. It is the unique regular five-tournament up to isomorphism: fix a vertex and name its out-neighbors a,b with a→b and in-neighbors c,d with c→d. Then b must beat c,d and c must lose to a,b, after which degrees force a to lose to d. Its automorphism group is the translation C5: a point stabilizer fixes the oriented two-point out- and in-neighborhoods pointwise. The 24 labelings therefore split into two A5 orbits of 12. The reversing map x↦−x is even, so converse stays in each orbit. It is the nontrivial map from N_A5(C5)/C5 = C2 on each coset space.

The cusps of X(5) are (F5²−0)/±1. Under PSL₂(F5)≅A5 the stabilizer of [1:0] (here brackets mean only quotient by ±1, not projectivization) is the order-five unipotent group. Scalar multiplication by 2 gives the other fixed cusp of that unipotent group; it is the same equivariant involution as converse. The two cusp packets over each point of P¹(F5) are antipodes. No such equivariant lift exists for **unlabeled** tournament classes with their converse map: eight of twelve are fixed (two pairs), versus zero cusps. Even in characteristic two the rank of I+converse on the two permutation modules is 2 versus 6.

On a regular labeled A5 orbit join tournaments at arc Hamming distance 4. From R, distances 0,4,6,10 have counts 1,5,5,1; the other parity orbit has distances 3,5,7 with counts 5,2,5. The two five-element orbits of the cusp stabilizer are exactly det(v,w)∈{±1} and det(v,w)∈{±2}. Thus distance 4 gives one determinant relation, distance 6 the other. Swapping which identification is used (conjugating PSL₂ by a nonsquare-determinant GL₂ matrix and taking the resulting isomorphism with A5) exchanges the two relations. With det±1, around [e₁] the neighbors are [(x,1)], x∈F5, and their internal edges have x−y=±1, making a pentagon. The other five vertices have second coordinate ±2. They form another pentagon, each joined to two vertices in the first, and they are all joined to the opposite cusp. This is the icosahedral graph, with 30 edges and 20 triangular faces. It is a distance-4 graph of labeled regular tournaments, **not** the ordinary one-arc metagraph of unlabeled tournaments. The ordinary level-five ratio stays 8/2=4, with its global maximum behind the existing reversing-involution bound in the archive.

### Why 60 and −1/12 really touch this graph

The quotient Euler weight of the capped icosahedron is (12−30+20)/60 = 1/5−1/2+1/3 = 1/30. Before capping, remove the 12 cusps: the Euler weight falls by 12/60=1/5, giving −1/6 for PSL₂(Z). Equivalently the punctured level-five surface has χ=−10. Passing from PSL₂ to SL₂ divides the virtual weight by two: −1/6 becomes −1/12. The exact bookkeeping is 2/120 − 12/120 = −1/12. This is a puncture correction, not a derivation of the distinct analytic finite part ζ(−1).

Distance replay (p lists relabeled vertex names; any lexicographic pair order works):

    from itertools import permutations, combinations
    E = list(combinations(range(5),2))
    T = lambda p: tuple((p[j]-p[i])%5 in (1,2) for i,j in E)
    R = T(range(5))
    for parity in (0,1):
        A = {T(p) for p in permutations(range(5))
             if sum(p[i]>p[j] for i,j in E)%2 == parity}
        assert len(A)==12
        D = sorted(sum(x!=y for x,y in zip(R,t)) for t in A)
        assert D == ([0]+[4]*5+[6]*5+[10] if not parity else [3]*5+[5]*2+[7]*5)

## The π-factorial weighting improves the MRB tail exponentially

The archive's [Holtz port pipeline](../05-knowledge/results/holtz_tournament_port_pipeline_20261203/README.md) already separates wₙ=π^(n/2)/(n−2)! (mode 3) from actual ball volume (mode 5), and identifies the normalized shifted w as Poisson mean √π. Its moving-mean MRB error bound O(log λ/λ) can be sharpened to O(e^(−λ)) by retaining parity before averaging. This is a theorem about the weighting, not an evaluation of MRB at √π.

Let h(t)=−log t−γ, whose Laplace transform at n>0 is log(n)/n, by the derivative of the Gamma integral. In the weighted L¹ norm ∫e^(−3t)|h(t)|dt, convolution is submultiplicative, so g=Σ_{k≥1}h^{*k}/k! converges in that norm. Its Laplace transform gives bₙ=n^(1/n)−1 for n≥3. If S_N=Σ_{n≤N}(−1)^n bₙ and C is the MRB constant, summing a finite geometric progression then using dominated convergence yields, for N≥2,

    C − S_N = (−1)^(N+1) ∫₀∞ e^(−(N+1)t) g(t)/(1+e^(−t)) dt.

For M~Poisson(λ) the exact signed error is

    C − E S_(M+2) = −∫₀∞ e^(−3t) g(t)/(1+e^(−t)) · exp[−λ(1+e^(−t))] dt.

This is bounded by e^(−λ) ∫e^(−3t)|g(t)|dt, and is actually o(e^(−λ)) by dominated convergence after factoring out e^(−λ). An exact lower asymptotic does not follow since g is signed. The old [derivative Poisson median](../05-knowledge/results/mrb_derivative_poisson_median_20261210.md) is a different mechanism: it describes zeros of a tilted derivative, not alternating partial-sum smoothing. [Burns's source](https://marvinrayburns.com/ThegeometryV11.pdf) uses the same MRB limit.

## Two source checks: cutoff versus preservation

[Kurz, Part I and Part II §II.5](https://arxiv.org/html/2612.18485v1) reduces an extremal hull to balanced integer extensions. For two arms with a+b=n−1, the area is n+ab/2 and replacing (a,b) by (a+1,b−1) gains (b−a−1)/2. Five is the first size with two arms of length at least two in this construction; it is not a maximum of the area as n varies. The same marginal-ratio method explains the shifted factorial cutoff and is a comparison of proofs, not an identification of the hull with the cusp graph. The paper's distinct-direction extremal tree regime (n≤d+1) is a separate geometric cutoff.

[Freer's linked Lean theorem](https://github.com/cameronfreer/vc-simpler/blob/main/VCSimpler/FO/DecidableFirstOrderCounterexample.lean#L27-L40) gives a complete decidable graph theory with decidable ∀∃ axioms under the graph sentence coding, homomorphisms extending to elementary embeddings with the same underlying map, and ℵ₁ classes with no perfect set of pairwise nonisomorphic coded models. This is a useful distinction between an effective description, preservation by maps, and a selector for classes. Our finite analogue is only a preservation test: with converse as a unary function, the sentence ∃x (c(x)=x) distinguishes the two 12-point objects immediately. It does not transfer the infinite counterexample or its complexity to the metagraph.
