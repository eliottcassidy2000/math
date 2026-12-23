# Partial dyadic matches: Möbius torsion test and sparse binary exclusions

The [full matching Fermat characterization](https://github.com/eliottcassidy2000/math/commit/65b19f842bc9d5bb987d6550499356df19ab1c0d) leaves open partial matching for non-Fermat primes. There is a stronger elementary exclusion for all primes of binary Hamming weight THREE, as well as every p≡3 mod4 and primes with four one-bits all in even exponent positions. This turns the extra Smith directions into a very sparse polynomial test on the actual bits of p.

## 1. Exact Möbius torsion and sparse polynomial criterion

Work over an algebraic closure of F2. For u a primitive p-root, y=1/(u+u^(-1))=u/(u+1)^2. Put w=1/(u+1); thus y=w²+w. A translated pair y(v)=y(u)+1 is equivalent to w(v)+w(u) satisfying t²+t+1=0. Fix a primitive cube root ω. Solving w(v)=w(u)+ω gives the Möbius involution
 T(u)=(ωu+1)/(u+ω).
The other choice of cube root gives T(u)^(-1), because their product equals1. Also T commutes with inversion, and T(1)=1. For p>=5 a primitive p-root is never a pole. Hence u lies in an extra-depth reciprocal matching pair precisely when T(u)^p=1. T(u) is then not 1 (T invertible), so is primitive since p prime. There are four primitive underlying roots per unordered matched pair.

Equivalently evaluate
 F_p(X)=(ωX+1)^p+(X+ω)^p
at primitive p-roots. Its jth coefficient is binom(p,j)(ω^j+ω^(p−j)). In characteristic2 binom(p,j) is 1 exactly when j is a binary SUBMASK of p, by factoring (1+X)^p=prod_(bit e of p)(1+X^(2^e)). Since p≠0 mod3, the coefficient vanishes precisely for j≡2p mod3, and every other coefficient is the SAME nonzero scalar (the two possible surviving exponents mod3 are interchanged in the sum). At a p-root the j=0 and j=p terms cancel. Therefore the exact test is

 R_p(X)=sum_{0<j<p, j binary submask of p, j≠2p mod3} X^j ∈F2[X],
 #unordered extra pairs = (1/4) deg gcd(Φ_p,R_p) over F2.

If R_p=0 use the convention gcd(Φ_p,0)=Φ_p. Indeed all primitive roots satisfying the Möbius torsion condition are just the roots of that squarefree gcd, and they come in sets of four. This gives a second direct algorithm for the entire Smith matching count, with at most 2^weight(p) monomials. Also T commutes with fourth-power Frobenius; the equivalent reciprocal translation commutes with squaring in its real residue field.

## 2. Binary weight three: NO partial extra pairs

Write p=1+A+B, A=2^a,B=2^b, distinct a,b>0. If a,b even, p≡0 mod3, so p>=5 not prime. The remaining cases factor R_p completely:

* a,b odd: p≡2 mod3, forbidden j≡1. The surviving proper submasks are A,B,A+1,B+1. Thus R_p=(1+X)(X^A+X^B). At a primitive p-root the first factor cannot vanish; the other would force p | |A−B|, impossible since 0<|A−B|<p.
* a even, b odd (interchange if needed): p≡1 mod3, forbidden j≡2. Surviving proper submasks are 1,A,1+B,A+B. Thus R_p=(X+X^A)(1+X^B). The second factor cannot vanish at a primitive odd p-root; the first would force p | A−1, impossible with 0<A−1<p.

Hence the extra-depth matching is EMPTY for every prime of binary Hamming weight3. For a prime of binary weight2, p=2^a+1 is Fermat (p3 aside), and R_p=0 (a even, the two inner submasks both forbidden), recovering the full matching directly.

## 3. Four one-bits all even powers: no partial pairs

If p=A+B+C+D has exactly four one-bits, all even bit positions (one is 1), then p≡1 mod3 and forbidden submasks are precisely the sums of two selected bits. At u primitive p order, let a=u^A,b=u^B,c=u^C,d=u^D; product abcd=1. The residual test is
 R_p(u)=(a+b+c+d)+(abc+abd+acd+bcd).
Multiply by abc and substitute d=(abc)^−1:
 abc R_p(u)=(1+ab)(1+ac)(1+bc).
Every factor is nonzero because each relevant positive exponent sum of two bits lies strictly between 0 and p. Hence R_p(u)≠0. This proves the stated exclusion without classifying the other weight-four parity patterns.

## 4. Odd real Frobenius degree: no pairs

Let f=min{j>=1:2^j≡±1 modp}; all y lie in F_(2^f). The quadratic U²+αU+1 is split over that field if 2^f≡+1 modp, nonsplit if 2^f≡−1. By scaling U/α, this is determined by Tr(y²)=Tr(y), respectively trace0 or trace1. Thus all y have the SAME trace. If f is odd, adding1 flips trace, so no match exists. In particular p≡3 mod4 gives h odd and f|h odd; every such prime has no extra-depth pair.

If f is even and any matches occur, they either pair distinct entire Frobenius orbits or pair within one orbit by its f/2-power Frobenius. Indeed translation by1 is fixed-point-free involution commuting with squaring; within a cycle of size f it must be the halfway rotation. Thus the matching count is a multiple of f/2. If f=h (the doubling permutation on the real half is cyclic), one match forces full occupation, hence Fermat by the previous theorem.

## 5. Finite check and boundary of the claim

Independently generated the reciprocal continuant polynomial P_h over F2 and checked deg gcd(P_h(Y),P_h(Y+1)) for every prime p<=10,000 (odd h excluded directly as in section4). Only p=5,17,257 gave nonzero matching counts; all were fully occupied. This finite check is NOT used to claim general no-partial matching for larger primes. The sparse binary test above is exact for every prime and proves the stated low-weight and Frobenius exclusions; additional bit patterns remain a concrete torsion-polynomial problem.

## Archive crosswalk
- [Fermat/Bott clock](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fermat-bott-clock): full reciprocal translation is a real 2-primary geometry; the binary weight-three and even-position weight-four exclusions now use explicit submask factorizations, not an analogy.
- [Quartic edit bands](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/quartic-edit-bands): the four-bit case factors by the three genuine pair contacts (1+ab)(1+ac)(1+bc); named pairs rather than the total weight force exclusion.
- [Marked integral lattice](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-integral-lattice): each surviving Möbius orbit contributes four primitive roots but only one extra dyadic Smith pair. The gcd count retains EXACT matching multiplicity rather than a genus/degree coincidence.

This is an exact new set of restrictions on partial matching in the folded clock. It does NOT exclude hypothetical later Fermat primes, which necessarily have two one-bits and satisfy the full-matching identity. No proof that there are exactly five Fermat primes is claimed.
