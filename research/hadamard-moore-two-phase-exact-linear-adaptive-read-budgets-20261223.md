# Exact two-phase Moore read budgets: 1728+1520 hidden directions (pass 153)

Directory 000092: operational technology excluded. Independent extension of [energy mod16 complementary phase](https://github.com/eliottcassidy2000/math/commit/50df222bb3650cb823f6ccbb5fca2869f0555427). This gives a literal arithmetic tensor resource constraint on a finite graph, in the spirit of the user's pigeonhole/communication viewpoint.

Let x be orientation flip bits from reference, z=B x mod2, uniform even vertex subset E. Two requested output bits:
- q_A(z)=e(induced z)+(A z)_o mod2, the orientation energy N mod16 phase.
- q_L(z)=cut(z)/2 mod2, the cut-size mod4 phase of its named boundary.

The decomposition E=im(A|E) direct sum im(L|E) is orthogonal. q_A acts only on first summand and vanishes on its radical <1>; q_L acts only on second summand and is nondegenerate there. Thus outputs are INDEPENDENT for uniform physical x, not just uncorrelated. Their ranks r_A=v−rank L−1 and r_L=rank L−1 sum v−2. For hypothetical degree57 exactly1728 and1520, joint3248. No assumption on unknown Gauss signs needed.

## Sharp linear read complexity
A linear read may ask any parity of the physical edge bits. To compute one quadratic bit exactly by a nonadaptive linear bank, the common kernel of its read rows must lie in the polar radical: q(x+h)=q(x) for all x implies q(h)=0 and polarization with every x vanishes. Conversely if q vanishes on its radical (both here), reading coordinates of its nondegenerate quotient suffices. So exact minimum fixed linear reads for q_A,q_L are r_A,r_L; for both it is r_A+r_L.

Adaptive worst-case is drastically different: for rank 2m nondegenerate binary quadratic (plus zero radical), exact m+1 reads. Upper choose symplectic coordinates u,v with q=u·v+linear; read m u bits, then one v-parity determined by u. Lower via counting: each leaf of a decision tree of depth D with affine/linear read equations contains a number divisible by 2^(M−D) in a domain of dimension M. But each output population of a rank2m quadratic is 2^(M−m−1) times an odd integer (from Gauss magnitude), forcing D>=m+1. No assumption that queries fixed. For two independent phases of ranks2m_A,2m_L, perform the two algorithms; lower follows because each joint output population is exactly 2^(M−m_A−m_L−2) times an odd integer. Hence joint adaptive budget m_A+m_L+2 exact.

Degree d : fixed A/L/both; adaptive A/L/both
3: 4/4/8; 3/3/6.
7: 20/28/48; 11/15/26.
57 (conditional): 1728/1520/3248; 865/761/1626.

## Fixed raw physical read budget
If only individual edge flips may be read, every single physical edge is necessary in a fixed bank, even for either phase alone. Omitting edge uv puts its unit coordinate in kernel of observations; its boundary is e_u+e_v. For q_A, A(e_u+e_v) has support 2d (adjacent vertices' neighborhoods disjoint by girth3), neither zero nor all-ones, so outside radical. For q_L, L(e_u+e_v) has support 2(d−1) nonzero, outside radical. Hence no edge may be omitted. Fixed raw reads cost e=vd/2, 92625 for degree57, versus the linear budgets above. No claim on optimal adaptive raw-edge reads.

This is an explicit example where two bits require thousands of named linear directions for fixed recovery, exactly half plus two with adaptive feedback, and almost thirty times as many physical coordinates if arbitrary parity is disallowed. It arises from the specific cut/cycle quadratic geometry, not a generic pigeonhole estimate. The joint independence is important: aggregate bias and joint budget are exactly accounted for by the orthogonal complement.

## Atlas roots
- [Affine complement check kernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-complement-fixed-diagonal-check-kernel.md): missing physical directions live in a check code.
- [CRT marginal cycle faults](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-clock-marginal-cycle-fault-budgets.md): individual bits versus arbitrary parity observations.
- [Projected symmetric nullity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-projected-space-symmetric-nullity-continuation-weight.md): actual complement carries independent degrees of information.

Shannon's recently reported offset compression integer-bit frontier prices how a register is read, and Euclid's deck cover matching pays physical repair. This theorem provides the exact finite quadratic analogue. It does not use or establish existence of degree57.
