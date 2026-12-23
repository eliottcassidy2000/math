# Ordered first-excess defect strata and exact third-largest odd fibers

This extends [the central runner-up classification](https://github.com/eliottcassidy2000/math/commit/232dd99bef09b41abe31e878a82137160e54a9fb) and the [exact interval polymer switch](https://github.com/eliottcassidy2000/math/commit/5c3d29c288bc6f733b9584b4cc4db4102c66c44b). At fold m=2b−1, b>=5, every central word with exactly two excess defects strictly beats every central word with four or more excess defects, as well as every noncentral target. Thus for odd lane width r>=5 the **entire top (r+1)/2 distinct values**, not just top two, are exactly the defect-free maximum followed by all two-defect gap classes in explicit order. Moreover for large radices the first exponentially many defect strata are mutually separated.

## 1. Tighten the two-defect logarithmic switch budget

Keep C=binom(2b−1,b), z=(2b−1)/C, d=2/(b+1), T=[(1−z)^(-2)+2/(1−z)]/C. From the previous exact polymer proof, removing two marked defects increases log fiber weight by at least

    L_b = (2/C)[ d(1−T) − z/(1−z)^2 − d/(C(1−z)) ].

We improve the upper bound for the same marked removal. A singleton changes by d/C. At length l>=2, the toggled adjacency occupies the interior of l−1 intervals and the final edge of one. For each interior interval the absolute activity change is at most z^(l−1)/C (independent of the old pattern). At the final adjacency, however, all internal stay factors remain unchanged, and only the multiplicative final factor changes between 1 and alpha=1−d; hence the absolute change is at most d z^(l−1)/C. The derivative of log partition in each activity lies in [0,1]. If two toggled boundaries lie in one interval, telescope their changes separately. Therefore the log gain is at most

    U_b = (2/C)[ d/(1−z) + z/(1−z)^2 ].

This distinguishes the final physical mark from the interior l−1 transitions rather than charging all l positions the same worst-case loss.

For b=5, direct exact substitution C=126,z=1/14,d=1/3 gives U_b<2 L_b. For b>=6, C>=462 and z<=d/12<=1/42 (C>=6(b+1)(2b−1), true at b=6 and preserved by binomial growth). Then T<4/C. Writing l=CL_b/2 and u=CU_b/2, we have
    l≥d(1−6/C)−z/(1−z)^2 > d/2,
and
    u−l = d z/(1−z)+d T+d/[C(1−z)]+2z/(1−z)^2 <3z.
Since 3z≤d/4<l, u<2l. These strict bounds hold uniformly over lane count.

## 2. Exact ordering of the first two-defect stratum

Let F_max be the central parity-minimal fiber; its defect count is d0=0 for odd width, 1 for even width. Any central word with d0+2 defects reaches a top word by one removal, hence log(F_max/F)≤U_b. Any word with >=d0+4 defects needs at least two removals, giving log loss≥2 L_b>U_b. Thus the entire two-excess-defect stratum strictly dominates all further central strata for b>=5.

The prior noncentral theorem [232dd99](https://github.com/eliottcassidy2000/math/commit/232dd99bef09b41abe31e878a82137160e54a9fb) proves all two-extra-defect central words strictly beat every noncentral target (its weaker upper loss bound already suffices). Consequently there are no interleaved noncentral competitors.

For odd r, the exact trace difference between two-defect classes depends on g_k g_(r−2−k). One gap is odd, the other even. From the previously proved root representation, normalized odd h_n are strictly decreasing and positive; even h_n increase and h_2>0 for b>=4, while h_0<0. Hence the ordering is strictly decreasing as the odd gap increases through 1,3,5,...,r−2. No ties across gap classes occur. Thus:

* rank 1: defect-free alternating words, two named residues;
* rank 2: unordered gaps {1,r−3};
* rank 3: {3,r−5} for odd r>=7; for r=5 it is {3,0};
* all subsequent two-defect levels: increasing odd gap, until {r−2,0}.

Every two-defect level has exactly 2r named central residues because the odd and even gap lengths are different and distinguish the two gaps; the central digit word → residue is injective. There are (r−1)/2 such levels, all strictly above the remaining fibers, proving the top (r+1)/2 distinct count. The even-width two-excess-defect stratum is the three-gap score and remains a separate internal-order problem, but it too is globally separated from every higher-defect central target.

## 3. Exponentially many ordered defect strata for large b

For j>=0 define the jth stratum as d0+2j defects, when such masks exist. Repeated local switching gives
    j L_b ≤ log(F_max/F) ≤ j U_b.
Hence stratum j strictly outranks j+1 whenever j(U_b−L_b)<L_b. For b>=6, the explicit bounds above show that it suffices to take
    j < C/[3(b+1)(2b−1)].
This grows exponentially in b, independently of lane width.

We can also exclude all noncentral fibers over a long initial run of these strata. The peer's strengthened noncentral local repair gives factor 1+1/W with W=16b² for all b>=9. Therefore any stratum j lies strictly above all noncentral residues whenever j U_b < 1/(W+1), since log(1+1/W)≥1/(W+1). Using u<2d yields U_b<8/[(b+1)C], so it suffices that
    j < (b+1)C/[8(16b²+1)].
Consequently for every b>=9, all existing strata through J strictly follow the defect count order and precede all noncentral residues, provided J is smaller than BOTH displayed bounds. At b=9 this admits J=23 (when those strata exist); asymptotically the smaller bound is still exponential in b.

In those ordered strata there are exactly
    2 sum_(j=0)^J binom(r,d0+2j)
distinct physical central residues, before any noncentral word or larger-defect stratum (truncate J by admissible defect count). A defect mask determines a central word up to its global binary complement, and distinct such words are residue-distinct. This is a statement about the physical fiber rank partition; we do not assert all values inside a stratum differ.

Three archive joins: [Golay excursion-depth carry identity](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/euler_golay_excursion_depth_vs_carry_exact_eleven_identity_20261212.md), [named position clock](https://github.com/eliottcassidy2000/math/commit/47d5a08f82cc8895004712dea84c3dd0917ca671), and [Ferrers Rule90 overflow gap](ferrers-rule90-first-overflow-and-quarter-cost-gap.md). The boundary-specific final weight makes the budget sharp enough to separate complete strata rather than merely optimizing within one. No pi-digit or Collatz conclusion is asserted.
