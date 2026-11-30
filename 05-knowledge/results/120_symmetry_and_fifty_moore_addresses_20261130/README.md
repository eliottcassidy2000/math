# 120 as a symmetry rule, and an obstruction to fifty Moore addresses

**Proved:** packet/converse class formulas, a classification of the binary parity quotients, and nonexistence of a regularly translated fifty-address equitable decoder for degree 57. The last statement constrains an encoding, not existence of the Moore graph.

## 1. Four meanings of 120, and how the first two really generate classes

* In the [March permutohedron theorem](../../../01-canon/theorems/THM-207-permutohedron-transitive.md), 120 is the **number of labeled realizations of one transitive five-vertex class**. Inserting the greatest label in the order at each new size multiplies the inversion enumerator by \(1+q+\cdots+q^{n-1}\). Adjacent-order swaps are literal single-arc flips. Neither the 120 orders nor their adjacency are 120 distinct tournament classes.
* In the [factorial-gauge sequence engine](../session239_sequence_engines_20261110/burnside/PROOF.md), 120 is the degree-five factorial converting Burnside weights into integer class-size weights. In the later [quintic six-sheet packet](../six_sheet_tournament_cubes_20261128/README.md), it is the **order of the relabeling group** \(S_5\), now acting on a different set of six labels. This changes the edge-orbit structure.
* In the [marked Petersen support census](../moore_mazur_contacts_20261129/PETERSEN.md), 120 is an actual **automorphism order**. Five independent four-pair stars recover the five ground labels; therefore a ten-site chart has \(10!/120=30,240\) labeled Petersen supports. This does not make \(S_5\) an automorphism group of a tournament. Any even-order permutation automorphism group of a tournament would include an involution, which would reverse the arrow on a swapped pair.
* The [square-sum Leech chart](../square_sum_345_leech_divisor_balance_20261130/README.md) and [3→5 refinement](../rank_five_pollock_refinement_20261130/README.md) have \(\sqrt{\det}=120\), an integer lattice volume, not a group order. In the separate [order-13 Moore atlas](../moore_fixed_order_spectra_20261124/FIFTH-POWER-HALVES.md), 120 is the **middle candidate number of cyclic orbits** among 250, with the 30 and 210 alternatives. That reading assumes an order-13 action and does not say that five such orbits can be merged symmetrically.

### New converse-sensitive packet recursion

Let \(a_5(r)\) be the orientation classes of a marked packet of five vertices and \(r\) individually fixed outside vertices under ordinary \(S_5\) relabeling of the packet. Let \(a_6(r)\) use the six-sheet quintic action of the *same abstract group*. Write \(u=\binom r2\). Then
\[
\begin{aligned}
120a_5(r)&=2^{\binom{5+r}2}+20\,2^{u+3r+4}+24\,2^{u+r+2},\\
120a_6(r)&=2^{\binom{6+r}2}+20\,2^{u+2r+5}+24\,2^{u+2r+3}.
\end{aligned}
\]
The six formula is inherited; the two formulas can be used side by side. Only odd-order relabelings can fix an orientation. For the order-3 and order-5 types the numbers of vertex and internal edge orbits are \((3,4),(1,2)\) on five, versus \((2,5),(2,3)\) on six. Each new fixed outside vertex supplies one bit per packet vertex orbit plus one bit per previous outside vertex. Thus the three Burnside numerator channels evolve multiplicatively and need no larger orientation enumeration. These are marked orbit counts, not a recurrence for all unmarked tournaments.

Let \(f_s(r)\) count \(a_s(r)\)-classes unchanged by full converse. Applying Burnside to the enlarged relabel-and-converse group gives the merged count \((a_s(r)+f_s(r))/2\). More explicitly \(120 f_s(r)\) is the sum of fixed points of converse composed with each packet relabeling. On an orbit of an unordered edge of length \(l\), one free orientation survives exactly when going once around applies endpoint reversal with parity \(l\bmod2\). The only contributors on five are the fifteen double transpositions at \(r=0\), each with six edge orbits. An order-six relabeling on five contains a 3-cycle, on which its cube would reverse every arrow while fixing the sites. Other orders are eliminated because the square of an anti-automorphism is an odd-order automorphism, or because two sites are fixed.

On six, the ten abstract transpositions act as three swaps and have nine internal edge orbits. The twenty abstract elements of order six act as 6-cycles, with three edge orbits (cyclic distances 1, 2 and 3; the antipodal orbit is swapped after three steps). The fifteen double transpositions have two fixed sites and cannot contribute. An outside named vertex adds respectively three or one free bits. Two named outside vertices rule out every converse fixed point, because the arrow between them is fixed by the relabeling and reversed by converse. Thus
\[
 f_5(0)=8,\quad f_5(r>0)=0,\qquad
 f_6(r)=
 \begin{cases}(10\,2^{9+3r}+20\,2^{3+r})/120&r=0,1,\\0&r\ge2.\end{cases}
\]

| Packet + named vertices | Before converse | Self-converse in the marked quotient | After merging |
|---|---:|---:|---:|
| 5+0 | 12 | 8 | 10 |
| 5+1 | 296 | 0 | 148 |
| 6+0 | 280 | 44 | 162 |
| 6+1 | 17,504 | 344 | 8,924 |

In particular a naive multiplication by the number of marks cannot recover the marked self-converse distribution. The replay constructs the six complementary-pentagon partitions and computes every signed edge orbit directly. The [outer action on the six pentagon pairings](https://arxiv.org/abs/0710.5916) is the established finite-set construction used here.

## 2. Fifty equal addresses: the regular-symmetry theorem

The [ten-site decoder](../collatz48_ogg_carries_hoffs_ten_20261130/README.md) for Hoffman–Singleton has five sites per address and rigid affine crossings. A literal equal-fibre analogue at degree 57 has \(3250/50=65\) sites per address. Assume an **equitable** equal partition, meaning every site at address \(i\) has the same number \(B_{ij}\) of neighbors at address \(j\). Its symmetric nonnegative integral quotient satisfies
\[
 B\mathbf1=57\mathbf1,\qquad B^2+B=56I+65J.
\]
This is the usual quotient identity for the [Moore matrix](https://www.sciencedirect.com/science/article/pii/S0024379509003735). On the centered space the eigenvalues are \(7,-8\). If \(a\) is the multiplicity of 7, \(\operatorname{tr}B=15a-335\). The diagonal identity minus the row sum gives
\[
 B_{ii}+\sum_j B_{ij}(B_{ij}-1)=64,
\]
so \(e_i=B_{ii}\) is even. In a lift its local girth-five ball requires \(1+e_i^2\le65\). Equality for \(e_i=8\) would give a Moore graph of degree eight on 65 vertices: its centered conjugates \((-1\pm\sqrt{29})/2\) have equal multiplicities 32, contradicting zero adjacency trace. Thus \(e_i\in\{0,2,4,6\}\), and the possible \(a\)'s are \(23,25,\ldots,41\).

**Theorem.** If an integral symmetric nonnegative \(B\) solving the two quotient equations admits any regular permutation group on the 50 addresses, then \(B=7I+J\). That table has internal degree 8 and cannot lift. This rules out **every group of regular address translations**, not just a cyclic or a specified affine group. No lift of an address symmetry to the full graph is assumed.

**Proof.** A regular group acts transitively and has order 50. The diagonal is therefore constant \(e\); the diagonal identity gives \(0\le e\le10\), even. From \(50e=15a-335\) we get \(e\equiv2\bmod3\), leaving \(e=2,8\). If \(e=8\), then \(a=49\), and the full symmetric operator is \(7I+J\). For \(e=2\) we have \(a=29\), and we get a contradiction as follows.

The group has a normal abelian Sylow subgroup \(P\) of order 25, with an involution \(\tau\) in the other coset. On the \(P\)-fixed two-dimensional space the constant eigenvalue is 57 and the other eigenvalue is \(57-2k\), where \(k\) is the common degree between the two cosets. It is odd, so equals 7. It remains to place \(a-1=28\) copies of 7 in the \(P\)-nonconstant space.

Every complex character \(\chi\ne1\) of \(P\) occurs twice. The eigenvalue-7 multiplicity \(r_\chi\) in its two-dimensional sector belongs to \(\{0,1,2\}\) and is constant on its rational Galois packet, of size 4 or 20. Conjugation by \(\tau\) either swaps two such packets or preserves one:
* Swapped packets contribute \(2\phi r_\chi\), divisible by eight.
* On a preserved packet, the involution sends \(\chi\) to \(\chi\) or \(\chi^{-1}\): an exponent of order dividing two mod 5 or 25 is \(\pm1\). The two diagonal entries of the sector matrix are then equal. Indeed, writing regular coordinates as \(p,p\tau\), the two diagonal blocks are convolution on \(P\) by one integral kernel and its conjugate by \(\tau\). Symmetry makes that kernel invariant under inversion, so its values on \(\chi,\chi^{-1}\) agree. Each diagonal entry is an algebraic integer (a sum of roots of unity with integer coefficients). If \(r_\chi=1\), the two eigenvalues have sum \(-1\), requiring each equal diagonal entry to be \(-1/2\), impossible. Thus \(r_\chi=0\) or 2 and the packet contributes a multiple of eight again.

The total 28 is not divisible by eight. This rules out \(e=2\) and completes the proof.

This is independent of the older [Mačaj–Širáň](https://www.sciencedirect.com/science/article/pii/S0024379509003735) restriction forbidding an automorphism of order 65 (Lemma 15 and Proposition 8). Their result forbids using one genuine 65-cycle group as the equal-fibre supplier; ours forbids a regular group on the **addresses**, even if no full-graph action is requested. The [older two-valued quotient test](../moore_recursive_tournament_encodings_20261130/README.md) also rejects choosing one valency for each Hoffman–Singleton edge and another for each nonedge; the new argument allows arbitrary integral valencies.

## 3. A binary recurrence for the address sheets that remain

Here is a constructive search space for asymmetric quotients. Work mod 2 and write \(X=B\bmod2\). It is symmetric with zero diagonal; it satisfies \(X^2+X=J\). More generally let the size \(N\) be any even number and work over \(\mathbb F_2\). This equation already implies \(X\mathbf1=\mathbf1\): each diagonal of \(X^2\) is the row parity. Put \(P=X+J\). Because \(J^2=0\) and \(XJ=JX\), \(P^2=P\); it is a symmetric orthogonal projection fixing \(\mathbf1\). Conversely, a symmetric projection onto any nondegenerate subspace \(W\) containing \(\mathbf1\) fixes \(\mathbf1\) and has every diagonal 1: \(P_{ii}=(Pe_i,Pe_i)=(\mathbf1,Pe_i)=1\). Then \(X=P+J\) satisfies the required binary equation. This is a bijection, and \(X\) has rank \(\dim W\), since \(I+J\) restricts to an invertible map on \(W\).

Use \(H=\mathbf1^\perp/\langle\mathbf1\rangle\), a symplectic space of dimension \(N-2\). The orthogonal complement of \(W\) is a nondegenerate alternating subspace of \(\mathbf1^\perp\), disjoint from \(\langle\mathbf1\rangle\). If \(\dim W=\rho\), construct it by choosing a symplectic subspace of dimension \(N-\rho\) in \(H\), then one of its \(2^{N-\rho}\) linear lifts through the one-dimensional kernel. This generates exactly all parity boards of a specified rank. In particular their number is
\[
2^{N-\rho}\,
 \frac{|\operatorname{Sp}(N-2,2)|}
 {|\operatorname{Sp}(N-\rho,2)|\,|\operatorname{Sp}(\rho-2,2)|}.
\]
The group ratio follows by choosing symplectic bases of the subspace and its complement. The order \(|\operatorname{Sp}(2d,2)|=2^{d^2}\prod_{j=1}^d(2^{2j}-1)\) follows recursively by choosing a nonzero first vector, a partner pairing to one, and a basis of their complement. For \(N=50\) the relevant ranks are \(\rho=a+1\in\{24,26,\ldots,42\}\): the characteristic polynomial mod 2 has \(a+1\) roots 1 counted with multiplicity, and that is exactly the projection rank (the complementary generalized eigenspace is killed by \(P=X^2\)). An exact binary screen is not an integer quotient or a lift witness.

The rank-two base case is especially plain: it always gives an odd-by-odd complete bipartite graph. Write \(W=\langle\mathbf1,v\rangle\) with \(v\) of odd weight; projecting onto \(W\) gives \(P_{ij}=1+v_i+v_j\), so \(X_{ij}=v_i+v_j\). At six addresses this gives six labeled stars and ten labeled \(K_{3,3}\)'s. The six stars form one \(S_6\)-orbit with **stabilizer 120**, since the five leaves can be permuted freely. This is a new concrete appearance of the same factor in an address screen, not a tournament automorphism. The full binary census at six is 97 boards, with rank profile \(16,80,1\) at ranks \(2,4,6\). The replay checks all of them independently of the symplectic count.

## 4. A route that does not copy the fifty identical fibres

The [nested shell calculation](../nested_moore_shells_edge_grid_20261126/README.md) describes a different, conditional 50-address chart: if a hypothetical degree-57 graph contains an induced Hoffman–Singleton, the 50 seed vertices each label 50 private neighbors, and 700 vertices have no seed neighbor. Between private fibers the nonadjacent seed pairs carry 50-matchings. Each unaddressed vertex has one neighbor in each of the 50 private fibers. None of this asserts that the seed exists in every candidate: the [order-five fixed-graph approach](../moore_star_vs_hoffman_singleton_20261124/README.md) is one stricter case.

There is an exact intersection between the shell chart and an equitable 65-per-address chart if the latter has **one seed vertex per cell**. Let \(S\) be seed adjacency on the addresses. Then \(B-S\) records how many private neighbors of each seed vertex belong to each cell, with each row and column summing to 50. Each cell must have exactly 14 of the unaddressed vertices (65 minus one seed and 50 private). Also its own seed's private neighbors in the same cell number \(e_i\le6\). At least **2,200 of the 2,500** private neighbors therefore must move off their natural anchor label. The two encodings cannot just be the same partition with fourteen sites tacked onto each cell. The remaining constructive target is an irregular quotient together with actual matching and exception-layer data, not a repeated group table.

## Replay

Run node verify.js. It checks the packet actions and all signed edge-orbit counts, the numerical hypotheses of the fifty-address obstruction, and the entire binary census at sizes 2, 4 and 6. The obstruction and enumeration formulas have proofs above; no existence search for asymmetric quotients is claimed.
