# Finite-root projection cutoffs for split and nonsplit p-adic polynomials

2026-12-11. Extend [Hardy's quadratic projection cutoff](https://github.com/eliottcassidy2000/math/commit/5ce14f089d5dc4f32c9bef5612851ff442af6eb7) to monic integral polynomials of any degree. For split polynomials a weighted residue tree gives the **exact** least test precision. For arbitrary separable polynomials, a nearest-root rule gives a uniform discriminant cutoff, with a sharper bound for irreducible nonsplit factors. These are statements about local congruence roots, not global Hodge or Frobenius assertions.

Write F=p^c f, where c≥0 and f is monic and separable in Z_p[X]. Let A_n be the residues modulo p^n of actual roots in Z_p. For M≥n, project the solutions of F(x)=0 mod p^M to level n. The least M at which the projection equals A_n is one plus the largest valuation v_p(F(x)) on a false depth-n class, or n if larger. If there are no false classes, take n.

## 1. Exact split cutoff

Suppose all roots a_i lie in Z_p. Form their residue tree down to level n, with an occupied node u carrying N(u), the number of roots in its cylinder. For each occupied node u of depth <n with at least one empty child, compute the weight of the path to u: the sum of N over the nonroot tree nodes on that path. If W_n is the maximum of these weights, then the exact cutoff is

    M_min(n)=max(n,1+c+W_n).

Indeed a false depth-n residue first exits the occupied tree at an empty child. For every x in that residue, v_p(f(x)) is exactly the sum over occupied prefixes on the way to the exit: each common digit with a root contributes one. Conversely an empty child extends to false residues at depth n, all with the same weight. This also handles saturated nodes of arity p, where looking only at closeness to the nearest individual root would overestimate the cutoff.

If the degree d is less than p, every occupied node has an empty child. A largest weight is then achieved by following some root through n−1 digits before exiting. The formula simplifies to

    M_min(n)=max(n, c+n + max_i Σ_(j≠i) min(n−1,v_p(a_i−a_j))).

In degree two this gives c+n+min(n−1,v_p(a_1−a_2)) over odd p. At p=2, if the two roots first separate at depth n≥2, their shared node at depth n−1 has both children occupied. The optimal false branch exits one step earlier, giving max(n,c+2n−3) instead of c+2n−1, as in Hardy's result.

## 2. Nearest-root cut for nonsplit polynomials

All algebraic roots a_i of the monic f are integral. Put q_ij=v_p(a_i−a_j) and Δ=v_p(disc f)=2Σ_(i<j)q_ij. For x∈Z_p not an actual root choose an algebraic root a_i maximizing h=v_p(x−a_i). Ultrametricity, including the tie case by maximality, gives

    v_p(f(x))=h + Σ_(j≠i) min(h,q_ij).

If a_i is rational and x is in a false depth-n class, h≤n−1. This bounds its contribution by n−1+Σ min(n−1,q_ij).

If a_i is not rational, every Q_p-conjugate a_j has the same distance from x (the valuation on a finite extension is unique). Consequently h is at most C_i, the **minimum** of q_ij over the other conjugates. This bounds its contribution by C_i+Σ min(C_i,q_ij). These two tests give an explicit cluster-dependent sufficient cutoff: take 1+c plus the floor of the larger bound over all appropriate roots, and at least n.

In particular, regardless of the factorization, the simpler sufficient precision is

    M=max(n, c+Δ+1, c+n+floor(Δ/2)).

For the rational case, Σ_(j≠i)q_ij≤Δ/2. In the nonrational case h≤q_ij for some conjugate, so h+Σ min(h,q_ij)≤2Σ_(j≠i)q_ij≤Δ. This separates the precision needed to rule out nonsplit roots from the precision needed to locate rational ones. For surrounding polynomial-congruence context, see [James Wright, *On polynomial congruences*](https://www.pure.ed.ac.uk/ws/portalfiles/portal/30881352/LS_revised_II.pdf); the cutoff here follows directly from the displayed distance identity.

If f is irreducible of degree d≥2, all d roots are equally close to x, with common valuation h. Their pairwise contacts are at least h, yielding v_p(f(x))=d h≤Δ/(d−1). Thus precision c+1+floor(Δ/(d−1)) already kills all false positives. This bound can be attained in every degree prime to p: f=X^d−p^(dh+1), h≥0 integral, has all root valuations (dh+1)/d and is irreducible, because the constant term of a proper factor would have nonintegral valuation. Its discriminant has valuation (d−1)(dh+1), and x=0 attains the maximum dh+1.

### Finite check

The exact split-tree maximum was compared with literal enumeration of all false classes for p=2,3,5,7, n=1,…,4, and every nonempty root subset of {0,…,7}: 4,080 cases. This includes residue trees with no false classes and trees whose deepest occupied node has every child filled.
