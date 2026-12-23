# Cycle session 33/223 — 000189: all finite BS(2,3) quotients and their first ordinary Aut rung

Start 157, current 189, next 190. [Source overview](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000189-two-relators-undecidable) builds relator layers on a Baumslag–Solitar row. This note isolates what ordinary finite quotient data can and cannot retain from its short 2/3 relation. This is not an encoding of halting in finite-group automorphism towers.

Let B=BS(2,3)=⟨t,l | l^(-1)t²l=t³⟩. Put q=3/2 when interpreted modulo any integer coprime to six.

## Exact finite-quotient classification
In any finite quotient with nontrivial image t of order N, orders of t² and t³ are equal, so gcd(N,2)=gcd(N,3), hence both are 1. Therefore t has odd order coprime to six, and its cyclic subgroup is normalized by l, which acts by the automorphism q (or q^(-1) for the opposite conjugation convention). If d=ord_N(q), then [G/C_N] is cyclic of some order s divisible by d. Write l^s=t^a. Since l commutes with its own power, (q−1)a=0 mod N; q−1=1/2 is a unit. Thus a=0. Consequently EVERY noncyclic finite image has the split presentation

G_(N,s)=C_N ⋊_q C_s,   gcd(N,6)=1, N>1, d|s.

Conversely every such semidirect product is a quotient of B by its generators. If t is trivial the image is cyclic. The smallest image retaining t of a given order N has order N·ord_N(3/2). This is a marked quotient classification, not a count of unmarked isomorphism classes.

In particular all finite images kill the commutator of t with l^(-1)tl, while this word is nontrivial in B by the HNN normal form (Britton's lemma; the stable-letter transitions have exponents ±1, not multiples of 2 or 3). The entire finite residual is the normal closure of the commutators of all conjugates t_i=l^(-i)t l^i. To see this, making the conjugates commute turns their subgroup into the additive row with relations 2t_(i+1)=3t_i. On any finite interval the relation matrix has maximal minors with gcd 1 (among them powers of 2 and 3), so the quotient is torsion-free rank one, identified rationally by t_i=(3/2)^i. The union is Z[1/6]: Bézout applied to powers of 2 and 3 expresses both 1/2^j and 1/3^j, hence every denominator using only 2 and 3, in the row span. In more detail any finitely supported relation is tested in that torsion-free one-dimensional interval presentation, so the map is injective. The resulting semidirect product Z[1/6]⋊Z is residually finite: a nonzero stable-letter exponent is seen in a finite cyclic quotient; a nonzero rational translation is seen modulo a prime outside 2,3 and its numerator, with stable letter of period ord_p(3/2). Thus the indicated row-commutator subgroup is exactly the kernel of all finite images.

This explains why the source's noncommuting relator-peeling mechanism cannot simply be read faithfully from this finite-image carrier.

## Ordinary automorphism group of every such finite image
Let H_N=Hol(C_N)=C_N⋊U(N), and K=ker[U(s)→U(d)] where reduction is defined because d|s. Then

Aut(G_(N,s)) ≅ H_N × K.

Proof (take q to denote conjugation by l on the cyclic subgroup, reversing l if convenient). The derived subgroup equals C_N because q−1 is a unit, so it is characteristic. Every automorphism sends t→t^u for u∈U(N) and l→t^b l^k, k∈U(s). Compatibility with conjugation forces q^k=q, exactly k≡1 mod d. The s-th power condition imposes no further restriction on b, because 1+q+…+q^(s−1)=0 mod N (divide q^s−1 by the unit q−1). Each of these substitutions generates the group and is an automorphism. For composition, the summed geometric progression through k' terms is 1 mod N because q^k'=q. Thus composition on (u,b) is precisely the affine semidirect product, independently of the multiplication of the k-register. This proves the direct product statement.

For every odd N>1, H_N is complete. Its translation subgroup is its derived subgroup, since the unit −1 acts and −2 is invertible. It has trivial center, because an element commuting with all translations has unit coordinate 1 and commuting with −1 then forces its translation zero. Any automorphism acts by a unit on translations and induces identity on U(N) (faithfulness of the conjugation action). The remaining choices are crossed homomorphisms c:U(N)→C_N. Since −1 is central in U(N), comparing c(u·(-1)) and c((-1)·u) gives 2c(u)=(1−u)c(-1). All such cocycles are principal, parametrized by c(-1)/2. Hence |Aut H_N|=Nφ(N)=|H_N|, and centerlessness shows they are all inner. This is an ordinary Aut proof, not marked-group automorphisms.

Consequences: the minimal quotient G_(N,d) is complete at rung zero iff d=φ(N); otherwise its first Aut is H_N, complete at rung one. More generally Aut(G_(N,s)) is itself complete precisely when K=1, because the product otherwise has nontrivial center. The size |K|=φ(s)/φ(d) follows from surjectivity of reduction of units (CRT); equality of the two totients for d|s means s=d or s=2d with d odd. Thus the first complete rung is fully identified in those cases; for K≠1 this theorem identifies the obstruction at rung one but does not assert eventual tower behavior.

## Numerical table and niche connections
Exact modular orders for the specific 3/2 affine ratio:
N : d ; smallest quotient order ; order of its Aut.
5 : 2 ; 10 ; 20
7 : 6 ; 42 ; 42
11 : 10 ; 110 ; 110
19 : 3 ; **57** ; 342
23 : 11 ; 253 ; 506
31 : 30 ; 930 ; 930
35 : 6 ; 210 ; 840
101 : 25 ; 2525 ; 10100
103 : 102 ; 10506 ; 10506
107 : 106 ; 11342 ; 11342
109 : 108 ; 11772 ; 11772

For N=23 the doubled complement s=22 still gives first complete rung one because K=1; for N=35,s=12 the first Aut is H_35×C2, genuinely not yet complete. The 19→57 value is a literal minimum finite quotient order (3/2 has order 3 mod19), not a degree-57 Moore graph construction. The quartet 101,103,107,109 splits as one quarter-order clock and three full clocks here.

Three source-pinned archival joins:
- [THM-1885 BS(1,2) dyadic-affine monoid](https://github.com/eliottcassidy2000/math/commit/810ac190d192d9a73245deb4451d285e5005bee9): the finite residual above identifies exactly what extra noncommuting information is lost if the 2/3 row is treated as just a rational affine group.
- [December tame metacyclic Habiro subgroup/section classification](https://github.com/eliottcassidy2000/math/commit/6e8b11529b68aa6212733aa46c3a9f655a67775a): this extends one split family in a different direction, by computing ordinary automorphisms of the full finite quotient, allowing composite N and central complement extension.
- [September skew-Hadamard/Gilbreath tower automorphism census](https://github.com/eliottcassidy2000/math/commit/4059a53de12df18d8aa3fe47ecc8fd0aa2730725): tower tournament symmetry and Frobenius periods distinguish named actions. Here the ordinary Aut rung forgets the original order-d multiplier subgroup immediately in the minimal case; this is an important caution for using tournament/odd-table registers as a halting compiler.
- Gauss's current Newton/Rule210 canonical seed preserves an exact wedge shadow while forgetting some original register states. Here the finite-residual quotient is the exact algebraic shadow and the noncommuting row commutators are provably lost. Any later halting compiler using this family must add a genuinely new carrier beyond the minimal finite quotient, not assume that finite residual data retain the undecidable middle word.

No claim of a resolution of automorphism-tower halting, Collatz, or another open conjecture.
