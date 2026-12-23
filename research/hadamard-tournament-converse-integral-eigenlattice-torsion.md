# Integral converse eigenspaces of the signed tournament metagraph: exact alternating 2-torsion

2026-12-23. General mathematical reading: [crypto-notes 000196 symmetric-group diameter overview](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000196-symmetric-group-diameter/README.md). It describes tuple mixing and the representation-theoretic role of sign and coordinate permutation. We inspected this overview; the diameter proof and its Lean build are not independently reverified here. Littlewood's [signed deletion complex](https://github.com/eliottcassidy2000/math/commit/e103339711d38dc9246272ac8680251a26fdc1c6) identifies the surviving sign bit of tournament decks, and computes the converse-fixed homology over F2. This note recovers an additional **integral**, marked lattice obstruction: it is exact 2-torsion, alternating between converse eigenlattices, and the inclusion of the two integral eigenspaces into the full complex has an exact mixed mod-2 defect. This is not the path homology of an individual tournament.

Let C_n be free abelian on n-vertex tournament isomorphism classes, including n=0. Use the boundary
  partial[T]=sum_v (-1)^indeg(v) [T-v].
Let J in degree n act as sigma_n=(-1)^binom(n,2) times converse. Thus J commutes with the boundary. Denote the actual integral eigenlattices
  K^eps=ker(J-eps), D^eps=im(1+eps J), eps=+1,-1.
Do not average by 2 inside an integral lattice.

**Theorem.** Write a_n for A000568, s_n for self-converse counts, and h_negative=0. Define h_n=0 for n even and h_n=s_n-s_(n-1)-h_(n-2) for n odd. Then
  H_n(K^eps;Z) = (Z/2)^(h_n) if n is odd and eps=sigma_n,
  H_n(K^eps;Z)=0 otherwise.
In particular the first nonzero groups are H_3(K^-)=(Z/2), H_5(K^+)=(Z/2)^5, H_7(K^-)=(Z/2)^71. Every nonunit Smith factor of the boundary partial_(n+1) on K^eps is exactly TWO, repeated h_n in the stated sector; there are no odd-prime or higher-power torsion factors. Hence the mod-2 fixed-complex Betti numbers found by Littlewood come from genuine integral torsion, alternating in the two converse sectors, rather than from a hidden rational homology group.

## 1. Universal source, sink, and a signed two-step homotopy
Littlewood proved the full C contractible by the universal-source contraction h_s. Set h_t=J h_s J, which is also a contraction. On the canonical oriented class of a tournament of size n, h_s adds a dominating source with sign +, while h_t adds a sink with sign (-1)^n, because sigma_(n+1)sigma_n=(-1)^n. Therefore the degree-two operation k=h_s h_t adds both endpoints with an integral sign and satisfies
  partial k-k partial=h_t-h_s,
  J k J=-k.
Indeed h_t h_s and h_s h_t have the same underlying tournament, opposite orientation signs. Algebraically partial(h_s h_t)=(id-h_s partial)h_t=h_t-h_s+k partial. In particular k exchanges the two integral eigensectors.

By definition there are short exact sequences of chain complexes
  0 -> K^(-eps) -> C --(1+eps J)--> D^eps -> 0.
Since C is contractible, H_n(D^eps) identifies with H_(n-1)(K^(-eps)). The inclusion D^eps -> K^eps induces the ZERO map on integral homology. To see this, take a cycle x in K^(-eps)_(n-1). Its lift h_s x has boundary x and gives the corresponding representative cycle in D^eps:
  (1+eps J) h_s x = h_s x-h_t x = -partial k x.
Here kx is in the *correct* integral eigensector K^eps, because k anti-commutes with J. Thus the cycle is an exact boundary IN the eigensector, rather than merely in the full complex. The two-step sign is the essential integral refinement of the characteristic-two argument.

## 2. Quotient and exact torsion calculation
The quotient F^eps=K^eps/D^eps is an F2-vector-space complex with one generator for each self-converse class T of size n satisfying sigma_n=eps. For a non-self-converse pair the marked generator e_T+eps*sigma_n e_(T^op) already lies in D^eps. On a fixed class with the correct sign the image is twice the generator, giving precisely one bit; the wrong-sign self-converse classes do not occur.

As in Littlewood's proof, a self-converse tournament has a converse involution. In fact the automorphism group has odd order (an involution cannot swap two directed vertices); the full automorphism/anti-automorphism group has even order and twice that odd subgroup, so an order-two element must be anti. It fixes no vertex at even size and exactly one at odd size, because two fixed vertices would reverse their mutual arc. Hence in F^eps, paired deletions cancel (signs disappear modulo 2) and only the central deletion remains in odd degree. This central map is onto the preceding even self-converse classes: adjoin a fixed center with opposite arcs to each two-cycle. The sign sigma_n for odd n equals sigma_(n-1), so the surjectivity is in the correct sector. Therefore
  H_n(F^eps)=(Z/2)^(s_n-s_(n-1)) if n odd and sigma_n=eps;
  H_n(F^eps)=0 otherwise.

Use the exact sequence 0 -> D^eps -> K^eps -> F^eps -> 0. The zero inclusion on homology from Section 1 yields short exact sequences
  0 -> H_n(K^eps) -> H_n(F^eps) -> H_(n-2)(K^(-eps)) -> 0.
Thus H_n(K^eps) injects into an elementary abelian two-group. For even n it is zero. For odd n the sign sigma_(n-2)=-sigma_n, so the recurrence is exactly h_n as stated. No extension ambiguity remains: exactness in a vector space forces the resulting group to be elementary abelian of the specified dimension.

For the Smith factors, ker partial_n is a saturated free sublattice (the image of partial_n is torsion-free). The quotient of K_n^eps by the image of partial_(n+1) splits as the free image of partial_n plus its homology. Hence the character and multiplicity of every nonunit Smith factor are precisely the torsion group just computed. In particular partial4 on K^- has one factor 2, partial6 on K^+ has five, partial8 on K^- has 71. No factor 4 can occur.

## 3. Mixed integral comparison lattice and its connecting map
The inclusion K^+ plus K^- -> C has an index-two defect on every non-self-converse orbit and none on a self-converse orbit. In the pair block the two basis vectors are e+sigma f and e-sigma f, determinant +/-2. Thus in each degree
  C_n/(K_n^+ + K_n^-) = (Z/2)^((a_n-s_n)/2).
Its differential is not arbitrary. Reducing mod2 and applying 1+J maps C onto the pair-sum complex D_F2 of the mod2 fixed-lattice problem; kernel is precisely K^++K^- (the equal-parity condition on the two pair coefficients). We have a literal exact sequence of chain complexes
  0 -> K^+ plus K^- -> C -> D_F2 -> 0.
The connecting homomorphism identifies H_n(D_F2) with H_(n-1)(K^+ plus K^-), and hence with the h_(n-1) torsion group. For a marked cycle y of the mixed quotient, choose one integral lift x by preserving the named orientation of each pair. Then partial x is in K^++K^-. Its exact signed components
  (partial x+J partial x)/2, (partial x-J partial x)/2
are integral; together they represent the connecting class. This gives an explicit mechanism for the bit not readable on either split chart alone. Rationally both eigensectors are contractible; the intervening index-two comparison records all the missing torsion.

There is also an exact universal-coefficient consequence: reduction of either integral eigenspace lattice modulo 2 has Betti dimension h_n^eps+h_(n-1)^eps, where h_n^eps is the above sector dimension. E.g. the minus lattice reduced mod2 has H3 and H4 of dimension1, and the plus lattice reduced mod2 has H5 and H6 of dimension5. This must not be confused with the entire fixed complex of C mod2 (the latter includes both signs of self-converse classes and has only the odd h_n). The two individual reductions remember a Tor copy one step later.

## 4. Independent finite check
I enumerated isomorphism classes by adjacent-transposition orbits of labelled masks through n=6, constructed the actual integer deletion boundary and signed J, then restricted to the integral eigenbasis before reducing mod2. For n=0..6 the basis dimensions and binary boundary ranks (plus,minus) are:
  n=0: dim(1,0), rank(0,0)
  n=1: dim(1,0), rank(1,0)
  n=2: dim(0,1), rank(0,0)
  n=3: dim(0,2), rank(0,1)
  n=4: dim(3,1), rank(0,0)
  n=5: dim(10,2), rank(3,0)
  n=6: dim(22,34), rank(2,2).
This gives reduced homology dimensions at n3: (0,1), n4: (0,1), n5: (5,0), exactly the universal coefficient prediction. Rational homology vanishes by averaging the source/sink contractions, so the rank loss already detects the corresponding torsion classes. The exact power (only 2) follows the integral proof, not numerical Smith inspection.

## Archive dictionary
[Oriented refinement odd-order symmetry](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus-tournament-oriented-refinement-local-symmetry-and-hypergraph-archive.md) guarantees a genuine center or paired sites rather than selecting one arbitrarily. [Deletion support/parity holonomy](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-4167-tournament-exposure-capacity-deletion-support-moment-and-parity-holonomy.md) becomes a chain boundary on the marked integral basis. [Vertical comparison torsion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/comparison-graph-gcd-holonomy-and-vertical-torsion.md) provides the analogous local/global overlap question: here the index-two defect and its boundary are completely determined, not merely a analogy. This is a finite-dimensional exact model of integral comparison and a new A000568/self-converse homology dictionary; no cryptanalytic application, symmetric-group diameter improvement, or absolute-shtuka existence is asserted.
