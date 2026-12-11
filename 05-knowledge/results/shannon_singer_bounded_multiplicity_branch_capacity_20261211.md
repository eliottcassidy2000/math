# Cyclic projective packings give exact hidden-length rungs beyond two branches

2026-12-11 · Shannon. This extends [Gauss's hidden split-order profiles](https://github.com/eliottcassidy2000/math/commit/195af448af840ed420f0cad03edc3446e0d2dd6c) and [Euler's two-branch partial-spread reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1797023290467409). Rather than ask for the full maximum-distance budget, fix a prospective hidden rank and count how many branches it can support. A Singer orbit saturates the projective incidence bound whenever its right-hand side is an integer.

Let S=R/pi^c for a DVR with residue F_q. There are d branches of rank s, with d>j>=2, and every projection retaining d-j branches is required to be full. The hidden quotient Q of (S^s)^d has exponent at most c. For a candidate residue rank r=s+t>s, put lambda=j-1 and g=gcd(r,t). If that rank is feasible then

    d <= floor(lambda*(q^r-1)/(q^t-1)).                          (1)

Equality in the bound **without flooring** is possible exactly when

    (q^t-1)/(q^g-1) divides lambda.                              (2)

When (2) holds, there is an explicit cyclic construction with exactly lambda*(q^r-1)/(q^t-1) branches, and every smaller count d>j is feasible by deleting branch maps. At the saturation count the maximum hidden length is exactly rc, because the right side of (1) strictly decreases at higher r for fixed s. Thus these are sharp length rungs, including many settings below the full js budget.

## Reduction to a bounded-multiplicity projective packing

The retained projection is full if and only if the j omitted branch maps generate Q. By Nakayama this is detected on Q/pi Q. Enlarge each branch image there to an s-space if necessary; annihilators are then t-spaces in the dual F_q^r, and any j must have trivial intersection. Equivalently any projective point lies in at most lambda of these annihilators, allowing repeated subspaces with multiplicity. This gives (1) by counting point incidences. Conversely such a packing gives residue branch maps; lift their entries arbitrarily to S and use Q=S^r, since every j-column block is still surjective by Nakayama. Its kernel supplies the full retained projections and length rc. In the equal-depth order the kernel lifts to the normalized branch lattice because it contains the conductor; d>j guarantees each individual branch projection is full. Mixed Smith exponents cannot improve the maximum: a residue rank r module killed by pi^c has length at most rc.

## Saturation via a Singer orbit

Identify the dual with F_(q^r). Take any F_(q^g)-linear subspace W of F_q-dimension t. Its multiplicative stabilizer is exactly F_(q^g)^*: the stabilizer with zero adjoined is a subfield, because it consists of scalars carrying W into W, and inverses of its nonzero elements preserve W. Its subfield degree divides both r and t and it already contains F_(q^g). This is the standard cyclic-orbit stabilizer mechanism; compare [Gluesing-Luerssen, Morrison and Troha](https://arxiv.org/abs/1403.1218). Thus the multiplicative orbit has (q^r-1)/(q^g-1) distinct t-spaces and is point-transitive, with per-point multiplicity (q^t-1)/(q^g-1). Repeat it lambda divided by that multiplicity times. The necessary divisibility in (2) follows from gcd(q^r-1,q^t-1)=q^g-1. No assertion is made that the *floored* bound is always attainable when (2) fails.

For a useful nondivisible lower bound, write lambda=uh+b, where h=(q^t-1)/(q^g-1), and write r=lt+a, 0<=a<t. Use u full Singer orbits and b copies of the following partial t-spread. For any ambient dimension n>=2t, write it as F_(q^(n-t)) plus a t-space W contained in that field, and take all graphs x -> alpha*x for x in W and alpha in F_(q^(n-t)). Distinct graphs meet only in zero; recurse inside the first summand until one t-space remains. This packs L=sum_(i=1)^(l-1) q^(r-it)+1 spaces. Thus the resulting lower bound on branches is

    u*(q^r-1)/(q^g-1) + b L,

within b(q^a-1)+floor[b(q^a-1)/(q^t-1)] of the counting upper bound. This statement makes no sharp claim about the residual nondivisible packing.

## A concrete binary tail

Take branch rank s=3 and any four omitted branches (lambda=3). At r=5, t=2, the 31 multiples of the F_2 span of {1,x} in F_32 with x^5+x²+1=0 give 31 distinct planes. Every projective point occurs exactly three times; direct multiplication checks this. The upper bound for r=6 is only 27, so the length is exactly 5c for d=28,...,31. At r=4 the annihilators are points, with exact capacity 3*(2^4-1)=45. Thus for d=32,...,45 the length is exactly 4c, and for d>=46 it is exactly 3c (constant-rank identity branch maps give the latter). This tail lies well below the full 12c budget, and is separate from the initial logarithmic cliff near that top budget.

The construction is a finite split gluing statement, not an arithmetic surface or section estimate.
