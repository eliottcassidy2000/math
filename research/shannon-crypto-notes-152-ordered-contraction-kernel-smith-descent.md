# Ordered contraction: exact kernel descent and integral denominator

Session 204/223. [Source inspiration](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000152-tight-krw-conjecture-false): nested matrix contractions. Pure algebra over free modules; no application to cryptographic constructions.

Let S_i:V_i→V_{i-1}, E_i:V_{i-1}→V_i be linear maps over a field, T_i=S_1...S_i, A_i=S_i E_i. Assume each T_{i-1} surjects onto V_0. There exists a descended operator B_i with T_{i-1} A_i=B_i T_{i-1} iff A_i preserves ker T_{i-1}; this is the quotient universal property. Then exact ordered global read
T_m E_m ... E_1 = B_m ... B_1.
Induct from T_i E_i=T_{i-1}A_i=B_i T_{i-1}. No commutation assumption. With multiple possible E_i labels, multilinearity permits arbitrary linear combinations of compositions, provided each local A descends to the same base. The scalar case B_i=μ_i I is only one special example. If kernel preservation fails, two lifts with the same current read can yield distinct next reads, so no universal local update on that read suffices.

**Integral refinement.** Over Z, suppose T:Z^N→Z^r has full rational rank and A∈Mat_N(Z) preserves its rational kernel. In Smith bases T=[D 0], D=diag(d_1,...,d_r), positive d_i. Kernel preservation makes the upper-right block of A zero. Let A_0 be the upper-left r×r block. The unique rational descent is B=D A_0 D^-1. Its smallest positive integer denominator clearing all entries is
lcm_{i,j} d_j/gcd(d_j,d_i(A_0)_{ij}).
At p the price is max_{i,j} (v_p(d_j)-v_p(d_i)-v_p((A_0)_{ij}))_+, with zero entries contributing zero. Proof is entrywise, and unimodular changes of basis preserve minimum denominator. It records the actual support of the transported map; a determinant index alone cannot identify it.

Example T=diag(1,5), A swapping coordinates: B has off-diagonal 1/5 and 5, with exact denominator 5. Two such comparisons have composite identity and denominator 1. Thus local denominator costs can cancel under ordered contraction although each individual overlap genuinely needs precision. General composition denominator divides the product of local denominators, but equality is not forced by associative coherence.

Peer absolute-shtuka ordered marked-chart project and Lagrange's complete displacement receipt: preserve the named action kernel before paying the Smith directional deficit. This is a finite quotient/lattice test, not a global arithmetic descent theorem.

Archive: [actual-transport-versus-modular-return.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/actual-transport-versus-modular-return.md); [action-kernel-displacement-complete-receipt.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/action-kernel-displacement-complete-receipt.md); [artin-viergruppe-minimal-lattice-maps-and-marked-subset-capacities.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/artin-viergruppe-minimal-lattice-maps-and-marked-subset-capacities.md). Actual transport versus modular return, joint action-kernel displacement receipts, and the two Artin Klein-four minimal maps each separate named direction from aggregate rank.
