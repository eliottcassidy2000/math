# A radius lower bound for universal reads on one Collatz chord page

In the [fixed-page construction](./collatz-chord-one-fixed-page-programs-all-tournaments.md), use a fixed labelled stencil and program it via the least-prime read of a genuine (1,2) triple with square sum K=k² on its second edge. The triple is then uniquely determined:

    w=(8K−9)/21, x=(4K−1)/7, y=(3K+1)/7.

For m labelled vertices put D=2^binom(m,2), the number of desired orientations. If one radius R realizes all of them with roots restricted to one residue mod B, then

    sqrt(7R/5 + 1) − sqrt(R) ≥ B(D−1).

In particular R is Ω(B² · 2^(m(m−1))) for m≥2. For the stronger pin k≡0 mod 3·2^b used in the construction, take B=3·2^b. The conclusion concerns this square-mark selector, not arbitrary encodings or unlabelled isomorphism types.

Proof: a fixed triple chooses one read prime and hence at most one labelled tournament. Distinct tournaments require distinct positive roots, and in one residue class their separation is at least B. The strict chord gives K>R. The circle gives 25K²−2K+2≤49R², hence K≤7R/5+1 (already substitution at the larger endpoint violates the inequality). This proves the stated length bound without assigning prime densities.

More generally, if the triples agree only in their actual coordinates mod 2^L, rather than carrying a fixed root residue, the displayed x,y formulas imply their squares agree mod 2^L. Their roots then lie in at most four residue classes modulo a common period Q≥2^ceil(L/2): for zero square residue use multiples of 2^ceil(L/2); otherwise remove the fixed valuation v of the root and use the at-most-four odd roots, obtaining period 2^(L−v). This still forces R=Ω(2^L D²) for D≥8. Finally square layers above R are individually spaced by more than 2sqrt(R) between successive positive roots; universal programming confined to a layer band of width H needs H>2sqrt(R)(D−1), even without any dyadic pin. Thus the least-prime selector may be universal when the mark varies, but it cannot be programmed on a narrow band or at low height.