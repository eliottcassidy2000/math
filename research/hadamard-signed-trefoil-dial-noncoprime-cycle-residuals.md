# Signed trefoil dial couplings: exact noncoprime and odd-cycle residuals

Fourth mathematical rotation pass, 000142. Read [intro](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000142-four-sphere-recognition-undecidable/tex/intro.tex), [dials and switch](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000142-four-sphere-recognition-undecidable/tex/idea.tex) (opening construction), and [group construction](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000142-four-sphere-recognition-undecidable/tex/group.tex). We isolate a much smaller group-theoretic chart of the source. No topology recognition proof or formal build claimed.

Let the source's dial group be
 Gamma(n)=< a_j (mod n) | a_j=a_(j+1) a_(j+2)^(-1) >.
The shift sends a_j=>a_(j+1). For a finite connected loopless signed graph G with vertices i assigned arbitrary positive integer periods n_i, take the free product of the Gamma(n_i), sharing one shift element sigma in its semidirect product with Z. For each edge ij impose
  a_(i,0)=a_(j,0)^epsilon_ij   (epsilon=+1 or -1).
Conjugating by sigma imposes that same relation at every named index. Let g=gcd_i n_i.

**Theorem.** The resulting quotient of the free-product base is exactly:
- Gamma(g), if every edge is positive;
- A_g, the abelianization of Gamma(g), if there is a negative edge but the signed graph is balanced (every cycle has positive sign);
- A_g/2 A_g if there is a negative-sign cycle.

The quotient of the full semidirect product retains one sigma in Z acting by the inherited shift on the resulting group. Different connected components can be handled independently by free product, sharing the same shift.

Proof. Root any spanning tree of the signed graph; by its relations every vertex dial is the root dial, or its inverse at the SAME named position, depending on the path sign. Its period must divide all n_i, hence divide g (because all periodicities are identities on the common indexed sequence). Every additional edge of negative cycle sign forces a_j=a_j^-1. If all edges positive, the source relations reduce exactly to Gamma(g), with inverse map from its presentation assigning each original dial generator to its common index.

If one edge is negative, its endpoints' recurrences give simultaneously
 a_j=a_(j+1) a_(j+2)^-1 and a_j=a_(j+2)^-1 a_(j+1),
because reversing every named generator does not reverse the order in the relation. Thus adjacent generators commute. Every generator is a word in any consecutive two by the recurrence, so the quotient is abelian, not merely a group with a specified signed orbit. The tree signs no longer matter to the additive relation; if balanced, no remaining constraints beyond the additive Gamma(g) presentation. In the unbalanced case, the negative cycle enforces 2 a_j=0 for each j. These are complete presentations: any additive assignment in A_g (or its exponent-two quotient), with signed tree-path assignments, satisfies every original relation and the negative-cycle constraints. Shift invariance follows because the normal closure of all the shifted couplings lies in the base, so sigma is not killed.

## Exact torsion rail

The common recurrence becomes (a_j,a_(j+1)) -> (a_(j+1),a_(j+1)-a_j), with integral matrix M=[[0,1],[-1,1]], M^3=-I, M^6=I. Thus A_g is the two-generator cokernel of M^g-I.
  g mod 6 = 0: Z^2
  g mod 6 = 1,5: 0
  g mod 6 = 2,4: Z/3
  g mod 6 = 3: (Z/2)^2.
In the unbalanced signed-cycle case A_g/2A_g is (Z/2)^2 iff 3|g, otherwise zero. All of this is exact, including mixed periods and noncoprime pairs. It explains the disappearance at (3,5) and residuals at shared factors 2,3,6 without confusing the nonabelian all-positive chart with a scalar gcd. The 3→5 change kills common periods because gcd(3,5)=1, not because of any statement about Fermat primes.

Separately, if we impose a SINGLE product relation prod_i a_(i,0)=1 among m coupled dials, we do NOT assert the nonabelian quotient above. Its abelianization, however, is exactly (direct sum_i A_(n_i)) modulo the image of the common map from Z^2; all shifted product relations follow from the two consecutive indices. Let a=# periods congruent 2/4, b=# periods congruent3, c=# periods divisible6. For c>=1 the base abelianization is Z^(2(c-1)) plus (Z/3)^a plus (Z/2)^(2b) (one free dial absorbs the common pair). For c=0 it is (Z/3)^max(a-1,0) plus (Z/2)^(2max(b-1,0)), since the two primary components separate by CRT. One global relation is therefore not the same as choosing graph-edge couplings, and scalar period alone misses this marked distinction.

Three archived connections: [mixed-carousel integral skew normal form](https://github.com/eliottcassidy2000/abstract-structures/blob/c8d214c170e4c209189c30edd47b9357ed353f09/frontier/mixed-carousel-integral-skew-normal-form.md), [signed cactus cycle coefficient law](https://github.com/eliottcassidy2000/math/commit/3f7abc5874bff91632731e544c5f56ff5cd46fdc), [signed CRT common-lift rail](https://github.com/eliottcassidy2000/math/commit/12336a24d928fcacb8ccf94d224779fcbe17886f). Here the odd-cycle holonomy genuinely changes the residual torsion (and a converse edge changes abelianization itself), but this toy graph of equality relations does not establish topology of the source manifold or a general absolute-shtuka proof.
