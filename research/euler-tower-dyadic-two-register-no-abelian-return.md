# The two-register dyadic entrance never returns to abelian

Refine [the distinct-exponent entrance](gauss-recaman-tower-history-rate-switching-banks-and-abelian-returns.md). For A=C₂×C_(2^m), m≥2, no positive iterate of ordinary Aut is abelian. At m=2 the first iterate is D₈ and repeats abstractly. At every m≥3 the *second* iterate contains a centerless S₃, preventing an abelian return forever.

Write a point of A as (x,y) modulo 2 and 2^m. Every automorphism is uniquely specified by an odd unit u and binary b,c:
```
(x,y) → (x+b y, u y+2^(m−1)c x).
```
Indeed an endomorphism has that form with its first diagonal coefficient initially arbitrary, and invertibility modulo 2A forces the coefficient to be one and u odd. Let F and H be the two pure shears, U the group of all scalar units on y, and z∈U the scalar 1+2^(m−1). Direct composition gives F²=H²=1, [F,H]=z, and U is central. Thus the first iterate is a central product of D₈=⟨F,H⟩ with U, meeting in ⟨z⟩. For m=2, U=⟨z⟩. Aut(D₈) is D₈: write a rotation generator r↦r^±1 and a reflection generator s↦r^j s, giving the usual inversion semidirect product of C₄ by C₂.

For m≥3, z has a square root R in U. For instance 5^(2^(m−3)) has order four and square z, as follows inductively from v₂(5^(2^j)−1)=j+2. Now i=RF and j=RH each square to z and have commutator z, so generate Q₈. They generate the whole first iterate together with U, and Q₈∩U=⟨z⟩. An automorphism of Q₈ fixes z, so it extends by the identity on U to the full central product. In particular an S₃ of automorphisms exists already on Q₈: with k=ij, cycle (i,j,k) for the order-three map, and use (i,j,k)↦(−j,−i,−k) for the involution. These satisfy the inversion relation. Both respect quaternion multiplication, and the group they generate acts faithfully on the three order-four axes. Therefore S₃ embeds in the second iterate. A centerless subgroup injects through every subsequent conjugation map because its intersection with the ambient center is trivial.

So this natural small solvable excursion cannot serve as an increment with abelian checkpoints. This argument does not settle entrances with two higher cyclic exponents, or the unrestricted finite-group halting conjecture.
