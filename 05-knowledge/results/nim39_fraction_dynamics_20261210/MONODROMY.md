# The simplex monodromy game and the two Kuratowski flow spaces

The simplex degrees $D=(2,3,6,18,36)$ give a cyclic integer operator $H$ on $P_D=\bigotimes_{d\in D} I_d$, where $I_d$ is the zero-sum lattice of the $d$-cycle. The earlier integral calculation gives $\operatorname{coker}(1-H)=\mathbb Z^{162}\oplus(\mathbb Z/2)^8$. Reducing the actual lattice modulo a prime $p$ and iterating $\Delta=1-H$ asks a different question: how many ticks does a signal take to enter its periodic part? Its complete list of transient Jordan lengths gives an exact answer and supports two precisely specified Nim games. [Integral calculation and construction from the simplex polynomial](../prime_cycle_surfaces_20261207/HOMOLOGY.md) · [The rectangular and exterior-square flow models](../pollock_gauss_circle_gap_spectrum_20261129/KURATOWSKI-RANK-36.md)

## An augmentation step over any prime

**PROVED.** Suppose $P$ is a finite-dimensional $\mathbb F_p$-space, $H^m=1$, and $L=p^{v_p(m)}$. Let $s_1,\ldots,s_b$ be the Jordan lengths of $1-H$ on its zero-eigenvalue primary part, including every block with multiplicity. For the diagonal action on $P\otimes I_m$ the new primary lengths are
$$
 \underbrace{L,\ldots,L}_{\dim P-b\ \mathrm{copies}},\qquad
 L-s_i\quad (s_i<L).
$$
The remaining primary components of $1-H$ are invertible. This gives a recursion on the full chain of degrees whenever the new degree is divisible by the old period.

Tensor the augmented regular module sequence by $P$. The middle module $P\otimes\mathbb F_p[C_m]$ with its diagonal cyclic action is free as a group module of rank $\dim P$; undo $H^j$ on the $j$-th slot. The factor of the group algebra supported at $H=1$ is $A=\mathbb F_p[u]/u^L$, $u=1-H$, since $X^m-1=(X^{m/L}-1)^L$ and $X^{m/L}-1$ has a simple root at 1. Projection to that primary component preserves exactness. The kernel of a surjection $A^n\to\bigoplus_i A/(u^{s_i})$ is $A^{n-b}\oplus\bigoplus_i(u^{s_i})$. Indeed lift cyclic generators of the $b$ summands and complete their reductions modulo $u$ to a basis of $A^n$; subtract lifts of all remaining images. The ideal $(u^{s_i})$ is a chain of length $L-s_i$. This proves the formula without choosing eigenvalues in an extension field.

| Degrees | Total rank | Transient lengths at 2 | Transient lengths at 3 |
|---|---:|---|---|
| $2,3$ | 2 | empty | empty |
| $2,3,6$ | 10 | two of length 2 | two of length 3 |
| $2,3,6,18$ | 170 | eight of length 2 | eight of length 9 and two of length 6 |
| $2,3,6,18,36$ | 5,950 | 162 of length 4 and eight of length 2 | 160 of length 9 and two of length 3 |

Initially $H$ has characteristic polynomial $X^2-X+1$, whose value at 1 is 1. Apply the lemma at the three successive divisible degrees. For every prime other than 2 and 3 all primary lengths at the last step are 1, with multiplicity 162. This explains the extra eight binary chains in the integral rank jump and shows why the 3-adic transient lasts nine ticks despite absence of 3-torsion in the final integral cokernel.

**PROVED.** For a uniformly random initial vector, the probability of having entered the periodic sector of $\Delta$ by tick $t$ is
$$
 p^{-\sum_i(s_i-t)_+}.
$$
The transient coordinates must lie in $\ker\Delta^t$ and the complementary coordinates are unrestricted. Thus at the penultimate tick the probabilities are $2^{-162}$ at tick 3 and $3^{-160}$ at tick 8. If a move applies any positive number of ticks up to first entry, with entry terminal, the value is the remaining number of ticks. Alternatively choose a Jordan splitting as part of the rules and advance just one transient chain per move: each chain is a heap of its remaining height. At maximal height on all chains the XOR is zero at both primes because every multiplicity in the final row is even. The dimensions and the maximal-height XOR depend only on the operator; implementing a move on an individual chain requires the chosen splitting.

## $K_5$ and $K_{3,3}$ as different games on actual flows

**PROVED.** Give the complete graph $K_p$, $p$ an odd prime, the rotation cycling its $p$ vertices. Its oriented flow space is $\bigwedge^2 I_p$. Give $K_{p,p}$ the simultaneous rotations of the two shores; its flow space is $I_p\otimes I_p$. In coefficient characteristic $p$ both have one chain of length 1. The first has $(p-3)/2$ additional chains of length $p$, and the second has $p-2$ such chains.

For the rectangle apply the augmentation lemma to $P=I_p$, a single length-$(p-1)$ chain. For the clique take the exterior-square sequence associated to $0\to I_p\to\mathbb F_p[C_p]\to\mathbb F_p\to0$. Contraction by augmentation maps the exterior square of the regular module onto $I_p$ with kernel $\bigwedge^2 I_p$ (choose any vector of augmentation 1 to check this). This contraction is the oriented edge boundary. The exterior square of the regular module is free of rank $(p-1)/2$ as a cyclic module: edges break into that many oriented rotation orbits of size $p$, taking one cyclic displacement from each pair $\pm r$. The same kernel calculation gives the answer. In coefficient characteristic different from $p$, diagonalization over a splitting field gives $(p-1)/2$ length-one fixed chains for the clique and $p-1$ for the rectangle, by pairing opposite nontrivial characters. All other modes are invertible under the difference.

| Flow graph | Coefficient prime 3 | Coefficient prime 5 |
|---|---|---|
| $K_{3,3}$ with synchronous shore rotations | lengths $3,1$, maximal independent-chain value $2$ | lengths $1,1$, value $0$ |
| $K_5$ with vertex rotation | lengths $1,1$, value $0$ | lengths $5,1$, value $4$ |

Thus the characteristic at which the game first distinguishes the two axes comes from the rotation and the flow representation. The binary tests alone see two identical unit heaps. On the older $K_{3,19}$ rectangle with the 57-cycle, the flow characteristic polynomial is $\Phi_{57}$ and $\Phi_{57}(1)=1$. There is no transient chain at *any* coefficient prime. Its rank 36 measures the dimension of an invertible difference sector; the simplex tensor's last degree 36 produces the long chains in the table instead.

Run `python3 monodromy.py` for the small flow ranks and the successive kernel dimensions on the full 5,950-coordinate binary simplex tensor.
