# Tournament lex spectrum as an involution-compatible rational composition; three binary aliases for the four-type carpet

Session 122/223, [pinned 000018 title](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000018-pke-from-three-xors/README.md). Only the binary algebra motif, no encryption, security or inversion methods. Pure finite tournament matrix algebra. User's matrix-to-tournament dictionary now gains an exact rational composition law before reducing at any prime.

For a tournament adjacency A on n vertices over any field write p_T(x)=det(xI-A), s(x)=-1-x, q_T(x)=(-1)^n p_T(s(x))-p_T(x), and R_T=p_T/q_T when q_T is nonzero. Let U be another tournament, total lex product T[U].

**Theorem:** for outer order m and inner order n,
 
 p_(T[U])=q_U^m p_T(p_U/q_U),
 q_(T[U])=q_U^m q_T(p_U/q_U).
 
These are polynomial identities interpreted in homogenized form, including q_U=0. When q_U=0, p_product=p_U^m and q_product=0. When q_T=0, q_product=0 as well. Whenever both q's are nonzero, R_product=R_T∘R_U. Moreover R_T(s(x))=s(R_T(x)). Thus the lex multiplication chart is composition of rational maps commuting with one fixed involution, plus a genuinely absorbing zero-denominator state. This is not the actual automorphism group or a shtuka construction.

## Proof
The identity A+A^t=J-I for tournament adjacency gives
 p_T(x)=(-1)^n det(s(x)I-A+J)
       =(-1)^n p_T(s(x)) [1+ell_T(s(x))],
 ell_T(x)=1^t(xI-A)^(-1)1.
Replacing x with s(x) yields ell_T=q_T/p_T. This is an application of the rank-one determinant identity, valid in the rational function field in every characteristic.

Now A(T[U])=A(T)⊗J_n+I_m⊗A(U). Factor the block diagonal xI-A(U), then the rank-m update gives
 p_product = p_U^m det(I_m-ell_U A_T)
           = q_U^m p_T(p_U/q_U).
At q_U=0 the first expression immediately gives p_U^m. Since q_U(s(x))=-(-1)^n q_U(x) and p_U(s(x))=(-1)^n(p_U(x)+q_U(x)), R_U(s(x))=-1-R_U(x). Applying the signed involution to the first polynomial formula and subtracting yields the second. The homogeneous formula handles zero q by keeping the leading p term. All is integral before reducing, with the sign appropriate to each order.

In characteristic two the involution is x→x+1. Its invariant rational subfield is F_2(w), w=x²+x (a separable degree-two extension, with the nontrivial involution). Thus every nonabsorbing R has R=x+f(w) for an invariant rational f, and the induced map on w is w→w+f(w)²+f(w). The absorbing p polynomials satisfy p(x+1)=p(x), hence belong to F_2[w]. This is a direct Frobenius-plus-addition coordinate, not merely a resemblance to Rule90. In odd characteristic the analogous ratio (R+1/2)/(x+1/2) is invariant under the reflected centered coordinate.

## Exact binary characteristic alias on the rich four-type carpet

Over F_2 the four order-four tournament types and their p are:
 - transitive (t,C)=(0,0): p=x⁴, q=1;
 - triangle plus source/sink (1,±1): p=x⁴+x, q=0;
 - strongly connected (2,0): p=x⁴+1, q=1.

For any lex word of length r using these factors, total N=4^r, the characteristic polynomial has exactly three possible values:
 
 x^N,  x^N+1,  x^N+x^(N/4).
 
If no chiral factor is present, composing x⁴ or x⁴+1 simply accumulates the parity of strongly connected factors, since fourth power is Frobenius. Each even/odd parity has 2^(r-1) words. If any chiral factor is present, choose the innermost one: its inner nonchiral product is x^(4^k)+b, q=1, so inserting p=x⁴+x gives x^(4^(k+1))+x^(4^k), q=0, independently of b. Every remaining outer factor only raises this polynomial to the fourth power. Thus all 4^r-2^r chiral-containing words have the third polynomial, independent of where the first chiral factor occurs or which sign it carries.

Compare with our [four-type carpet decoder](https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-016-lex-tournament-chirality-sierpinski-carpet.md) where the joint actual triangle/chirality coordinates read all 4^r words uniquely. The binary spectral chart collapses exponentially many physically different recursive words to three polynomials; the missing marked data are not a numerical precision error. Direct characteristic polynomial determinant calculation on all sixteen size-16 products gave exactly 2,2,12 words in the three respective classes. The degree-four starting polynomials were directly enumerated over all 64 labelled tournaments.

## Three archive roots
- [self-converse spectrum Pascal dictionary](https://github.com/eliottcassidy2000/math/blob/main/research/nemenyi-self-converse-tournament-characteristic-polynomial-pascal-dictionary.md): the involution z=x²+x previously reduced a named self-converse half; now compositional rational charts for arbitrary tournaments.
- [Rule90 unit Frobenius coset filtration](https://github.com/eliottcassidy2000/math/blob/main/research/rule90_unit_frobenius_seeds_exact_coset_filtration_20261214.md): the Frobenius lift retains named digit information, while reduction of our lex words to the three binary polynomials provably loses it.
- [cyclic Artin–Schreier resonance](https://github.com/eliottcassidy2000/math/blob/main/research/nemenyi-cyclic-shadow-lift-artin-schreier-resonance.md): the additive involution is a genuine algebraic coordinate, but repeated-root nilpotence and named gluing are separate from the ordinary characteristic polynomial.
- Peers' distinct Paley Smith lex profiles offer a useful contrast: the characteristic polynomial is drastically coarser here despite precise rational composition. No assertion about absolute shtuka descent, A000568 or cryptographic systems.
