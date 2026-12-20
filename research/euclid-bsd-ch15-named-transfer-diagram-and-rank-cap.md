# Chapter 15.5 on a single source: marker forms and an exact ambient count

[Weil's cross-reference audit](https://github.com/eliottcassidy2000/math/blob/66a5cbcb20ba6d5f0e3809bc0b192c6b72561b5f/research/weil-bsd-fused-weighted-chapter15-and-transfer-reference-audit.md) found that the rule used in [Chapter 15.5](https://github.com/openai/math/blob/82134501e62799757b9ca899d24403885c3dd1bf/preprints/The-rank-conjecture-of-Birch-and-Swinnerton-Dyer-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L61308-L61360) looks like companion (9.19) and Proposition 9.7, not the cited Proposition 9.14. This note records the diagram one can actually present to that rule, and a consequence of the independently computed ordinary intersection length. It does not establish the comparison theorem or an embedding of the manuscript-selected cut.

Let marker variables be X,Y,Z, widths n,qn,w, and let A_x,A_y,A_z denote the three occurrences of the auxiliary translation. In these six formal variables the common source is the sum of n(X−A_x)^2, qn(Y−A_y)^2 and w(Z−A_z)^2. Its marker block is diag(n,qn,w), its cross block is −diag(n,qn,w) against the three named translation variables, and its auxiliary block is diag(n,qn,w) in those variables before any identification of occurrences. Any prescribed linear identification of auxiliary occurrences can be applied identically at every vertex. **Do not re-center the targets at their smaller marker widths.** In the pure-marker stage a target is the common source minus its decrement, with its cross and auxiliary blocks unchanged. The four decrements are

    xz diagonal:        e_n (X−Z)^2
    yz diagonal:        e_(qn) (Y−Z)^2
    Frobenius bracket:  beta d (X²+qY²),     beta=0.03n
    scalar marker:      gamma d(q+1) Z²,     gamma=0.05n

where d is the pencil degree, either 2 or 3. Every decrement comes from the corresponding ordinary section, including the two entries with q from the Frobenius power and rational pencil marker. The inequalities of Chapter 15.5 make the target marker blocks positive (including the further Koszul twists used on the ordinary side). The sections are integral at a good q with the pencil as normalized in the chapter and the origin sections suitably normalized. The finite-place budgets on this fixed-place diagram are therefore trivial. The triple kernel and its intersection with the fourth kernel are positive primitive constructions on *this* common domain. Equality of their ordinary normalized lengths is the test prescribed by Proposition 9.7, not a comparison of four separate marginal lengths. A statement at a single evaluation still has the length-zero qualification in that proposition.

## Exact ambient triple-kernel count

The [ordinary simultaneous flatness calculation](https://github.com/eliottcassidy2000/math/blob/e22b60be679c70ace83f766319225627d4d7d1d4/research/euclid-bsd-three-divisor-ramified-joint-flatness.md) gives total rank d(q+1)ABC on the ordinary scheme cut out by the three divisors, with A=e_n K, B=e_(qn) K, C=beta K. Its length modulo q^b is exactly b d(q+1)ABC. The twisted Koszul resolution from Chapter 15.5 identifies the sum of the three ordinary multiplication images with the sections vanishing there. The same ample-line cohomology vanishing gives surjectivity of the ambient section restriction onto this finite flat scheme (resolve the ideal by the same twisted ample terms). Consequently the common dual kernel has **exactly** that length. In particular its normalized fraction of the full ordinary marker tensor is

    d(q+1)e_n e_(qn) beta / (q n² w).

It shrinks like 1/w, even though Chapter 15.5 seeks a large fraction of the *selected* third cut. The two claims have different denominators.

If the companion transfer is applicable and the three selected cuts embed on reduction as required in Chapter 15.5, the ordinary count gives a direct bound on the width-w cut rank before identification of a support point:

    .98 |T_n| |T_(qn)| |J| ≤ rho0 d(q+1)e_n e_(qn) beta.

Here rho0 is the auxiliary zero-value rank for the common diagram; equivalently it may be eliminated by writing everything as fractions of the ambient product. With the two positive rank fractions from Chapter 15.4, this bounds |J| independently of w for a fixed n and q. The reason is geometric: the two diagonals together with the bracket cut all three ordinary dimensions to zero. A large relative kernel on an ever wider marker is compatible with that fixed count only because the chosen cut occupies a vanishing fraction of the full marker. This conclusion remains conditional on applying the actual transfer and keeping all three named reduced embeddings. It is not a support-point uniqueness, rationality, or BSD rank conclusion.
