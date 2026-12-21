# The thick affine seal survives through thickness 2p

For odd p≥5 let R=Z[y]/(p,y)^n, A=R_add and H=R^×⋊Aut_ring(R), acting additively by unit multiplication and ring substitution. Extend [Fermat’s characteristic-translation and first collision argument](https://github.com/eliottcassidy2000/abstract-structures/blob/972d043ecc2a64a8cdf73255c9a1328a903da49c/abstract-concepts/thick-affine-rails-complete-at-two-through-first-scaling-collision.md). The result is **N_Aut(A)(H)=H for n≤2p**, and hence the thick-rail tower first completes at ordinary rung two for 2≤n≤2p. The prior argument supplies n≤p and characteristic A at every thickness; it suffices to show the linear assertion for p+1≤n≤2p.

## Step 1. Eliminate all low upward aliases

For g normalizing H, first use a multiplier to fix 1 and a substitution to fix y, as in the source. These normalizations remain valid at any n: the additive cyclic summands have lengths n,n−1,…,1, so the image of 1 is a unit and the normalized image of y has a nonzero tangent y coefficient. The resulting g normalizes the stabilizer of 1, namely the ring substitutions. Because it fixes y, it commutes with each affine substitution y↦dy+bp. In particular it preserves the scaling-weight spaces, indexed by degree modulo p−1, and commutes with T:y↦y+p.

Induct on i=2,…,p−2. In the n≤2p range the only possible higher term of g(y^i) is a·y^j with j=i+p−1, if j<n. There is no lower term of that weight. In gT(y^i)=Tg(y^i), compare the y^(j−1) coefficient. All lower degrees have already been fixed, and the left side has no such term. The right coefficient is ajp, in the cyclic summand of order p^(n−j+1). Since j is nonzero modulo p, a vanishes modulo p^(n−j), exactly its full precision in the y^j summand. Thus the high term is gone. The y^(i−1) coefficient gives ip(c_i−1)=0 modulo p^(n−i+1), so the diagonal c_i is 1 modulo p^(n−i). Thus g fixes every y^i up to p−2.

## Step 2. Use nonlinear substitutions to separate the doubled and tripled weights

If g fixes y^a it commutes with S_a:y↦y+y^a, because its conjugate in the substitution group has the same image of y. In particular g commutes with S₂ and S₃. Apply S₂ to y^(p−2). The coefficients of y^j for p−1≤j≤2p−4 are the binomial coefficients binom(p−2,j−p+2), all units modulo p. Those high degrees have distinct weights, and all lower degrees are already fixed. Projecting the equality gS₂(y^(p−2))=S₂(y^(p−2)) to those weight spaces shows g fixes these high monomials individually. This works even if the space of a fixed term also contains another, not-yet-read degree: the fixed-term quantization comes from its unit coefficient and the absence of any other *unfixed* term of that weight in the expansion.

At most three top degrees remain:
- For the odd degrees 2p−3 and 2p−1 use S₃ applied to y^(p−2). Their binomial indices are (p−1)/2 and (p+1)/2, both in range and nonzero modulo p. They have distinct weights, so they are read independently.
- For the even degree 2p−2 and p≥7 use S₃ on y^(p−3). The index is (p+1)/2≤p−3. It is the only remaining even degree. For p=5 use S₄ on y²: S₄ is now available because y⁴ was fixed by S₂, and (y+y⁴)² has top term y⁸ with unit coefficient.

Thus the normalized g is the identity. A is characteristic by the coprime-commutator argument in the source. Faithfulness and the central scalar −1 then remove the remaining automorphism cocycle by an inner translation, since 2 is invertible on A. This is an ordinary completion statement, not a marked substitute. The next different case is n=2p+1, where the first low term can mix upward into degree 2p and the coefficient jp used in Step 1 no longer reads its full precision.
