# Low-energy apolar base packing in general degree

[Shannon's quartic evaluation-matroid test](https://app.slack.com/archives/C0CR5PHT4LR/p1796969073407989) extends to arbitrary fixed apolar degree s when at least half of the inverse-system coordinates are nonconstant algebraic pieces. This supplies a uniform low-energy scan for many nonsplit types without any transitive stabilizer, including most of the factorization types where the [fixed-degree shell theorem](kaczynski_paley_fixed_apolar_degree_conference_shell_theorem_20261211.md) otherwise leaves a finite computation.

Let F lie in the degree-d inverse system of a given binary apolar operator of degree s, where d=(p−1)/2≥s−1. Suppose it has at least one nonrational root, and count as nonconstant coordinates:
* every term L_i^(d−m)Y^m attached to a nonrational root;
* the terms with m≥1 attached to a rational root of multiplicity at least two.

Write m_nc for their number. If m_nc≥ceil(s/2) and p is sufficiently large as a function of s, the p+1 rational evaluation rays contain **floor((p+1)/s) disjoint independent bases** of the dimension-s evaluation matroid. Thus any compatible odd-lift energy vector has some basis with total squared weight at most p(p+1)/floor((p+1)/s)=O_s(p). Enumerating choices on these bases costs O_s(p^(s/2+1)) per fixed operator, instead of p^s or the use of a special symmetry. This is a deterministic reduction of search, not a claim that every remaining type has been scanned.

## The new small-rank flat bound

Take a flat of rank r<ceil(s/2). Its evaluations satisfy a nontrivial linear dependency among any chosen r+1 nonconstant coordinates, allowing scalars in the algebraic closure (rank is unchanged by scalar extension). On an affine rational ray outside the apolar roots, this dependency is a sum

    Σ_i H_i(x) sqrt((x−α_i^p)/(x−α_i)) = 0,

using at most r+1 root groups. After combining terms in a group, the highest noncancelled inverse power in H_i is at most e_i−1. If this is a rational root the selected terms have only positive inverse powers; if nonrational its square root already has a half-pole. Thus at least one term gives a unique pole, and **no sign branch is identically zero**. The product over at most 2^(r+1) sign choices is a nonzero rational function with total pole degree at most s·2^(r+1). Every ray in the flat away from the removed roots and infinity is a zero. This gives

    |flat| ≤ B_(s,r):=s·2^(r+1)+s+1.

The argument is uniform in the chosen flat and the factorization, and is not a point-count heuristic.

In higher rank r≥ceil(s/2) the elementary vanishing-subspace bound suffices: s−r independent homogeneous forms of degree d vanish on the flat, so their common vanishing divisor there has degree at most d−(s−r)+1. Hence |complement of flat|≥(p+1)/2+s−r. There are no loops since a nonrational root supplies a pure power nonzero on every rational ray.

For b=floor((p+1)/s), the high-rank inequality implies |complement|≥b(s−r). For 1≤r<ceil(s/2), the same follows from the new bound whenever (p+1)r/s≥B_(s,r). The rank-zero inequality is immediate without loops. The [matroid base packing theorem](https://doi.org/10.4153/CJM-1965-062-4) now gives b disjoint bases. Averaging their energy and reconstructing the form from one low-energy base proves the scan bound. If p+1 is divisible by s these bases partition all rays. The useful range is before the large-p conference-shell theorem makes this scan unnecessary.
