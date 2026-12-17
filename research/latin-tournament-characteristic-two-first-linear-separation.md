# The first linear separation of the dihedral and quaternion Latin sheets

Extend the [three-port Frobenius parity cut](https://github.com/eliottcassidy2000/math/blob/1789969a109d5127b1f5094c9dc3f7f87583f24e/research/latin-tournament-three-linear-ports-frobenius-parity.md) and the [permutation/integral comparison](https://github.com/eliottcassidy2000/math/blob/4cd5de9fce4c2211587a128fd1680ad3afd2f7d8/research/latin-tournament-dyadic-dihedral-quaternion-port-vs-lattice-rank.md). The same selected Latin triangles have the same additive Smith lists; the counted objects here are group representations on a fixed named finite-field frame, not their conjugacy classes. Compare the previously archived [dyadic norm carry and Frobenius](../05-knowledge/results/heraclitus_dyadic_norm_sign_carry_trace_and_frobenius_20261212.md) and [Witt/Artin–Schreier phase atlas](project11-witt-artin-schreier-multiplier-sharp-sparse-phase-atlas.md).

Write m=2^s≥4, L=m/2, and use a^m=1, b a b^(-1)=a^(-1), with b²=1 for D and b²=a^L for Q. For q=2^f the first dimension n at which the representation counts differ is:

* n=3 if m=4 and f is odd;
* n=m otherwise.

At the first dimension d, the dihedral count exceeds the quaternion count by exactly

    2 |GL_d(F_q)| / ((q−1) q^(L−1)).

So extending F2 to F4 pushes the first order-eight difference from rank three to rank four, but no extension erases the rank-m difference. For every m≥8, the intermediate norms are soluble over F2 itself, and the first difference occurs exactly at rank m over every finite field of characteristic two.

## The truncated norm calculation

For a fixed unipotent image A of a, put t=A−I. The largest Jordan block has size d≤m. Inversion sends t to σ(t)=t/(1+t) on the truncated ring k[t]/t^d. The two square equations have equal counts for this A whenever one polynomial unit c has norm cσ(c)=1+t^L: multiplying B by c(A−I) then bijects the solution sets. This argument handles mixed Jordan blocks with no new choices, because the polynomial acts on every block at once. If d≤L, the target is identity.

Set u=t²/(1+t), so σ(t)=t+u and tσ(t)=u. Every formal power series can be written uniquely as F(u)+tG(u) by the leading valuations 2i and 2i+1. These identities give
     
    N(F+tG)=F²+uFG+uG²,     N(1+tG)=1+u(G+G²).

In the truncated ring the image of the norm is the restriction of the formal image, since every truncated unit lifts. Formal norms belong to k[[u]]. After the constant is normalized to 1, the u coefficient belongs to the image of G↦G+G², i.e. the absolute-trace-zero subspace. There is no restriction on higher coefficients: prescribing (N−1)/u with trace-zero constant lets one choose the constant root of G+G² and solve for each later coefficient in order. Thus the only low coefficient with a field-extension condition is the Artin–Schreier coefficient.

Repeatedly squaring t²=u(1+t) gives

    t^L = u^(L/2) + u^(3L/4) + ... + u^(L−1) + t u^(L−1),

where for L=2 the even part is just u. The last term has t-adic order 2L−1=m−1. The even part begins with u^(L/2), so for L≥4 it is an allowable norm correction over the base field. Likewise for L=2 it is allowable exactly if 1 has absolute trace 0. Hence, in the cases where the intermediate norm is allowed, c exists at every depth d<m. At d=m the last odd term is visible and cannot belong to a norm: after subtracting the even terms any nonzero series in u has even leading t-valuation. This obstruction cannot be removed by any extension of the coefficient field.

## Counts at the first separation

All matrices A whose largest block is smaller than d have equal dihedral and quaternion counts by the polynomial multiplier. At total dimension d, an A with block size d is one regular Jordan block. Its centralizer in GL_d is the truncated unit group U. All inverters of A are a fixed canonical inverter (the map σ on the truncated ring) multiplied by elements of U, so the number of dihedral choices is |ker N| and the quaternion choices are absent in the exceptional block. There are |GL_d|/|U| choices of that A. The gap is thus |GL_d|/|im N|. In both first-separation cases the visible norm coordinates are the nonzero constant, one trace-zero coefficient, and L−2 free higher coefficients; the denominator is (q−1)q^(L−1)/2. This yields 168 at m=4,q=2, the difference between 316 and 148.

Checked the image independently by enumerating truncated units. Tuples are (q,d,L,image size, target attained):

    (2,3,2,1,no)    (4,3,2,6,yes)  (8,3,2,28,no)  (4,4,2,6,no)
    (2,5,4,2,yes)   (2,7,4,4,yes)  (2,8,4,4,no)
    (4,7,4,96,yes)  (4,8,4,96,no)
    (2,15,8,64,yes) (2,16,8,64,no)

In odd characteristic the representation counts agree in all dimensions for every m. On the +1 eigenspace of the marked centre both actions factor through the same quotient. On the −1 eigenspace the rotation algebra is k[x]/(x^L+1). Inversion acts on a product of finite fields, in either exchanged pairs or single factors with a degree-two involution. The norm equation N(c)=−1 on each is soluble (use an exchanged pair (1,−1), or finite-field norm surjectivity). Twisting B there and leaving the +1 eigenspace unchanged gives a bijection. This generalizes the order-eight odd-field count.

The two characteristic-two defects have different meanings for a comparison model. One is failure to descend an Artin–Schreier coefficient from a split residue extension. The other is a missing odd jet which does not exist over any residue extension; it appears at the full rotation size. Grouping the same ordered word differently cannot alter either test, and neither is detected by an additive Smith list. This is a finite test for a marked Frobenius/gluing formalism, not its global reconstruction.
