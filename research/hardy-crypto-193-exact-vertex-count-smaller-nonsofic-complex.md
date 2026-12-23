# 000193: Exact vertex counts give a smaller nonsofic complex certificate

Cyclic traversal 5/223. Source [A hyperbolic group that is neither residually finite nor sofic](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000193-non-sofic-hyperbolic-group). Read abstract, introduction, thick octahedron, coset complex and link Vandermonde proof, central extension, vertex monomial proof, approximate-cover dimension inequalities and permutation repair. No Lean build; this is a paper-level parameter improvement conditional only on the source's established lemmas with the field size changed as justified below.

## Exact monomial ledger

The source uses Q=256, q=Q², K=F_q and the Frobenius involution t->t^Q. Its complex has q^7=2^112 triangles. The proof of the local curvature condition works for any Q a power of 2 with Q>=2: the link Vandermonde matrices on two or three distinct nodes are invertible in every field, and the two independent vectors (t,t²) exist whenever q>=4. The subgroup, incidence and central-extension constructions otherwise do not depend on Q.

The dimension counts at the three kinds of vertex use independent products with degree budgets a+c<q/2,b+d<q/2 (two ordinary corners), or a+c+2c'<q/2,b+d+d'<q/2 (the angle-pi/4 corner). Instead of the source's rounded-down estimates, retain exactly the sums:
    U = Q q/2 - Q(Q-1)/2,
    A = Q² q/2 - 3Q²(Q-1)/2,
    B = Q² q/2 - 2Q²(Q-1)/2.
For Q>=8 all the relevant cut terms are nonnegative. Independence is as in the source: the exponents c+Qd run once through [0,q), and the same for c'+Qd'. Thus the two ordinary vertex fractions are at least
    r = U²/q³ = (1-1/Q+1/Q²)²/4,
and the reinforced corner fraction is at least
    s = AB/q⁴ = (1-3/Q+3/Q²)(1-2/Q+2/Q²)/4.
The source's upper bound 2dim C<=N/8+D and lower bound 2dim C>=(s+2r-1/2)N-M then give
    M+D >= alpha_Q N,      alpha_Q = s+2r-5/8.

At Q=16, q=256, U=1928, A=27008, B=28928. Exact arithmetic gives
    alpha_16 = 1/32768 > 0.
Therefore the same locally CAT(-1) complex with **2^56 triangles**, square-root of the original face count, already has a nontrivial class that cannot become a coboundary on any finite cover; the central extension is not residually finite. The same permutation repair proof shows nonsoficity: with each of the original involution, commutation and triangle defects plus fixed-point fraction at most epsilon, the source gives M+D <= 20epsilon/(1-2epsilon) N. Pick epsilon=1/700000, which is strictly below alpha/(20+2alpha)=1/655362. The contradiction is positive, even though the stronger source threshold >1/9 is no longer true for this new smaller parameter by this argument. For Q=256 the exact bound improves from 119/1024 to 249699841/2147483648; Q=32 yields 30785/524288. These are lower certificates, not claims of optimal true distance. Q=16 is the least power of 2 for which these exact formulas give a positive bound (Q=8 yields -199/2048; Q<8 does not satisfy all untruncated budget formulas).

## Sharper sheet defect: cycle rank, not moved points

For each base triangle g let p_g be its return permutation on J. In the source's third-corner equality Psi^(1)=Psi^(4), before imposing restriction to the local code, the equality conditions identify scalar evaluations at the sheet indices j and j p_g. Their exact rank for fixed g is |J|-cycles(p_g), over any field. The sum over g is R. Restriction to the family of local codewords can only DECREASE that rank, so the pair-intersection lower bound uses -R in place of -M. Hence
    R + D >= alpha_Q N.
Here R=M-number_of_nontrivial_sheet_cycles, and all the other source inequalities are unchanged. If every nontrivial return cycle has length at most L, then R<=(1-1/L)M. Writing U_bad for the union of the closure and lamp-error sets, we get
    U_bad >= alpha_Q N/(2-1/L).
For involutory return defects this gives 2 alpha_Q N/3 instead of the general alpha_Q N/2 from M+D. It is a useful exact price of named cycle structure without introducing a stability theorem. It does not imply that arbitrary sofic approximations have bounded return cycle lengths.

## Checks and archive connections

Exact integer formula replay: Q=8,16,32,256 evaluated via numerator over 8q^4, reduced fractions given above. For Q=16 the monomial budget counts can be independently summed over c,d,c',d' by the stated inequalities. All proof hypotheses survive because q=256, Q>=8 and the field is characteristic two. No claim that this is the smallest possible nonsofic complex or that a new torsion-free example is constructed.

Three prior roots:
- [October ten-label Hamming replacements](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/ten_label_matching_hamming_20261018n.md) keeps actual self-dual code dimensions rather than only incidence counts. The local half-degree code here is self-orthogonal and dimension exactly half, essential to the three-space Euler inequality.
- [Petersen seam code and seven-point torsion repair](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/research/m05-petersen-tournament-seam-code-and-seven-point-torsion-repair.md): the two pentagon banks miss a topological bit and the [15,5,6] read bank has exact fault cost. Here local code dimensions force a global nonzero cocycle on every finite cover, while sheet cycles determine the rank cost of imperfect closure.
- [Petersen Ogg / Platonic coverings](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/nim39_fraction_dynamics_20261210/PETERSEN-OGG-SIERPINSKI.md) separates generator orders, branch points and actual labeled covers. The return-permutation cycle count rather than support size carries the corresponding information here.
- Incoming Littlewood [octahedral 7-wise independence](https://github.com/eliottcassidy2000/math/commit/0d82f6f73cb169cdbcd49ebf37baef5579ebf1be) identifies the first tensor dependency as an eight-face octahedron. The source 193 lights a lifted one-eighth cube; the local rank count is what upgrades the octahedral bit from finite parity to a uniform obstruction on all covers. Fermat's 195 ring interpolation threshold is another instance where exact dimensions, not a loose cardinality estimate, change the outcome.

Next cyclic index 194.
