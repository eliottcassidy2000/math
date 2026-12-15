# The exact Berggren Smith pair determines its parent

The [literal half-edge Smith calculation](https://github.com/eliottcassidy2000/math/blob/main/research/berggren-tetrahedron-smith-finite-projective-three-to-five.md) gives Smith factors (1,S,T) with S=2n(m−n), T=2mn(m²−n²). The [witness-prime ladder](https://github.com/eliottcassidy2000/math/blob/17999fadb9df3e6a0dcc813ad17a32747a0cd03d/research/berggren-fermat-witness-prime-smith-three-state-ladder.md) keeps only valuations. In contrast, retaining the **two exact positive integers** S,T already identifies the entire positive primitive parent, even without a volume frame. Reducing the two scalar integers modulo an odd prime can restore a genuine second sheet, controlled by √2.

## Integral inversion

Set x=n, y=m−n, so m=x+y. Given (S,T), form
     
    u=S/2=xy,    v=T/S−3u=2x²+y².
     
Then Δ=v²−8u²=(2x²−y²)². The two potential values of x² are (v+√Δ)/4 and (v−√Δ)/4. One is x², and the other is y²/2, which cannot be a nonzero rational square. Thus select the unique positive integer square, take its positive root x, and recover y=u/x and m=x+y. For an arbitrary proposed pair, require the divisions, the integer square-root conditions, and that x,y be positive coprime integers with y odd. Validate U and V by substitution, or equivalently use the displayed quadratic to deduce v=2x²+y² once u=xy. These requirements are sufficient. Square discriminant by itself isn't sufficient: u=6,v=18 has Δ=36 but candidate values 3 and 6. This proof is independent of the Fermat restriction; on the Fermat spine S alone is already injective by n=1.

## Exact odd-prime sheet counts

Work on the unit chart xy≠0 mod p for an odd prime p. This is a reading of exact Smith **scalars reduced** mod p^k, not a claim that the local Smith normal form provides their unit digits. The map (S,T) ↔ (u,v) is invertible on this chart. If α²=2, use z=y+αx and w=y−αx. The two observables give exactly
     
    z²=v+2αu,    w²=v−2αu.
     
* For (2/p)=1, work with the Hensel lift α∈Z_p. If Δ is a unit, every target that occurs has exactly four preimages at every precision (two up to simultaneous sign). The other sheet exchanges x,y by (x,y)↦(y/α,αx). On the singular locus at most one radicand is nonunit, because u is a unit. Thus the full fiber count at precision k is the product of the two independent scalar square-root counts. A nonzero square residue of valuation 2j<k has 2p^j roots; an odd valuation or a nonsquare leading unit has none; zero has p^⌊k/2⌋. This also prices the exact degeneration near y²=2x².
* For (2/p)=−1, take α in the unramified quadratic extension. The two equations are conjugate; choosing z fixes w=conj(z), and then x,y lie in the base ring. For an admissible unit-chart source, z is a unit since y+αx cannot vanish in the residue field. Every target that occurs has exactly two preimages at every precision, differing by simultaneous sign. This is one sheet after sign is forgotten.

Over the rationals the second sheet disappears, like the square-root field in the archived [leg-swap Gram chart](https://github.com/eliottcassidy2000/math/blob/edce9d042782c1ee339fcec8bd79480e33591e1e/05-knowledge/results/three_to_five_duality_berggren_platonic_petersen_faces_20261208.md), but the two involutions are different. For a literal mod-7 example, the two positive primitive parents (m,n)=(2,1) and (11,5) give (x,y)=(1,1) and (5,6). They are exchanged in the residue chart by α=3 and give identical residues (S,T)=(2,5) mod 7, despite different integer Smith pairs. This ambiguity is not the orientation-quartic twist, the rational-solubility question, or the loss from knowing only the determinant.

Replay: verified the integral decoder on all 12,707 primitive opposite-parity pairs m≤250 and the generic finite fibers over p=3,5,7,11,13,17,19,23,31,41,97. The number of generic residue images is (p−1)²/2 at inert primes and (p−1)(p−3)/4 at split primes, by removing the two singular lines before dividing by the orbit size. The integral inverse and finite-digit formulas above are algebraic, not extrapolation from the replay.
