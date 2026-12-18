# Uniform pin speeds turn universal darkness into a gcd of marked positions

The [common-block spectrum theorem](https://github.com/eliottcassidy2000/math/blob/8eb8de9606eb33e3172320234d6baddcfa6c717c/research/tournament-clock-universal-dark-poles-common-block-spectrum.md) has a closed form when all pinned bonds have the same speed s. On the n-bond path name the free positions F, numbered 1 through n, and put

    g = gcd(n+1, all j in F).

Then the universally invisible pole count is exactly g−1, with generalized gap parameters

    s [d − 2τ cos(πa/g)],   a=1,…,g−1,

where d=r+l and τ=sqrt(rl). This holds for every nonempty free set, including adjacent free sites, and does not depend on the positive costs used for the free probes.

Indeed at a free site of a universally dark mode the coordinate is zero. We may therefore replace the zero mass there by the constant pinned reciprocal speed, without changing the mode equation. The resulting uniform Dirichlet path has nonzero modes sin(πk j/(n+1)) for k=1,…,n, with the stated eigenvalue formula at frequency k/(n+1). Such a mode vanishes on all free sites exactly when (n+1) divides k j for all j in F. By Bézout this is equivalent to (n+1)/g dividing k. Conversely these sine modes vanish at every free site, so replacing their free mass by zero again keeps the eigenproblem intact. Endpoint or adjacent free marks force g=1, but that is not necessary: a single free mark coprime to n+1 kills every universal dark pole.

If one may add a free observation mark by actually unpinning a bond at a known position j, the new hidden count is gcd(g,j)−1, provided the remaining pins keep the same uniform speed and at least one remains. Each old dark mode either stays at the very same pole or becomes observable; no new universally dark poles appear. For example on 26 bonds (27 with the two endpoint positions counted by the Dirichlet interval length), free marks at 9 and 18 leave eight hidden modes; adding position 3 leaves two, and adding position 1 removes them all. This is a statement about the universal visibility of one marked phase, not a prescription that a requested free or pinned status is achievable under arbitrary box constraints.
