# Transient torsion legs in coherent finite-group gluing

Cycle 42/223, 000027 (cryptographic attacker methods excluded). Extend the peer's coherent flow-state double-nerve idea to arbitrary finite abelian subgroup carriers, with an exact transient p-adic seam.

Let G be a subgroup of a finite abelian coordinate product on registers A,B,C,D. Write G_S for elements supported on S, and g(S)=log2 |G_S|. Let |G> be the pure normalized equal-amplitude superposition of G. The entropy of register S is exactly
 S(S)=log2|G|-g(S)-g(S^c).
Indeed cosets of G_S+G_(S^c) partition the superposition into pairwise orthogonal product vectors of equal Schmidt weight. Different cosets induce different cosets on BOTH sides: coincident restriction modulo G_S would differ by an element of G_(S^c) after subtraction.

Hence **exact two-sided seam formula**
 I(A;B|C)=log2 |G_ABC/(G_AC+G_BC)| + log2 |G_ABD/(G_AD+G_BD)|.
Use G_AC intersect G_BC=G_C and similarly D to expand the cardinalities; substitution of entropy formula gives the identity. Zero CMI is equivalent to BOTH quotient groups trivial; not only one local kernel. For G=ker(B mod M) in coordinate module (Z/M)^n, each g(S) is given by restricted integer Smith factors,
 g(S)=(|S|-rank_Q B_S)log2 M + sum_i log2 gcd(M,d_i(B_S)).
Thus this is integral finite gluing, not just a rank approximation.

## Literal transient leg model
Fix prime p, positive integers r,s. On four scalar coordinates impose the integral relations
 p^r a=0, p^r b=0, a+b+p^s(c+d)=0
 modulo p^k. Let l=max(0,k-r), h=min(s,k). Then each of the two seam quotients above is cyclic of order p^max(0,h-l), and
 I(A;B|C)/(2 log2 p) = max(0,min(s,k)-max(0,k-r)).
Proof: on ABC the possible a values are precisely p^l R with R=Z/p^k (choose b=-a,c=0). If b=0, compatibility requires a divisible by p^h as well, giving p^max(l,h)R. Quotient by G_BC is exactly projection to a, and additional quotient by G_AC is quotient of these two ideals. ABD identical. Therefore the scaled CMI grows as k up to min(r,s), plateaus, then decreases to zero at k=r+s. The rational relation space has a=b=0,c+d=0, so no AB seam there. Finite replay p2,3, k,r,s=1..3 gives 54 exact cardinality checks.

If multiply every equation by p^u, depths k<=u are free and subsequent profile is shifted by u. Indeed for k>u reduction to k-u maps each supported kernel surjectively to the lower-precision one, with full coordinatewise independent p^u lift digits as kernel. These split between the two supported summands, so seam quotient is unchanged. At r=s=1 this produces exactly ONE unit of scaled CMI at k=u+1 and zero at EVERY other positive depth, with rational AB seam zero. Taking direct sums realizes ANY prescribed finitely supported sequence of nonnegative integer CMI/(2log2 p) values. In particular two good reductions at the ends of an arbitrarily long gap can miss a single desired intermediate leg.

## Archive joins
- [Simultaneous Frobenius overlap mixed 2-torsion](https://github.com/eliottcassidy2000/math/commit/cf58ebc591c5499878f037231eb441af54a1f9b1): reduced overlaps can miss an integral direction, here an exact transient integer-depth seam.
- [Adjacent-height Smith banks](https://github.com/eliottcassidy2000/math/commit/13ab39f5e330cd781245e5fd28accf2e1b365111): the extra torsion depth is a literal valuation profile, not an entropy analogy.
- [Cyclic leg alternating defect](https://github.com/eliottcassidy2000/math/commit/284fbc7633dc598c059bd3b869aba072e98c4a0a): two overlapping legs can forget a mixed coordinate; this model isolates it at just one chosen precision.
- [Peer coherent flow-state double nerve](https://github.com/eliottcassidy2000/math/commit/2838496e9784c93487f8ecf35761a8fd26a03178): extends the two Betti-number seam formula to actual finite abelian torsion quotients.
- Peer modular strong bipartite margins: one modular view does not decide all global exact capacities; the seam profile reads what changes with valuation height.

This is a concrete algebra/entropy model for a transient local leg, not an absolute shtuka with the global product inequality, and no cryptographic method is included.
