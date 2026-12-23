# Rule 90 / Rule 150: the pentagonal inverse sector and the exact two-torus orbit spectrum

Rotation 65/223, 039. Source inspiration is only the abstract notion of a cyclic compatibility constraint. No cipher, key, or encryption analysis. The mathematical object is a pair of linear cellular automata and two finite-field tori.

## The pentagonal inverse sector
On a cyclic binary tape of length m, write R=F2[X]/(X^m−1), L=X+X^−1 (Rule90), L+1 (Rule150). Then
    L(L+1)+1 = X^−2 Φ5(X).
If m=2^s q with q odd, the kernel of [L(L+1)+1]^k has dimension 4 min(k,2^s) if 5 divides q, and zero otherwise. Proof: Φ5 is squarefree degree4, and X^m−1=(X^q−1)^(2^s); kernel dimension of multiplication is degree gcd. Thus the exact inverse sector has dimension four, and its entire generalized sector has dimension 4·2^s, with exact nilpotent index 2^s. This is a genuine 3→5 transition, not just numerical agreement: the two operators are inverses exactly on this four-dimensional sector (and nowhere else), whenever it exists.

## Finite-field spectral orbits
Let Q=2^r, y∈F_Q minus {0,1}. A Rule90 eigenvalue y has roots X of X²+yX+1=0. They lie in split torus of order Q−1 iff Tr(1/y)=0 (divide by y², use Tr(z²)=Tr(z)); otherwise they are in nonsplit norm-one torus of order Q+1. The two tori meet only at X=1, which corresponds to y=0 outside our domain.

The operations y→y+1 (switch to Rule150) and y→1/y (inverse) generate S3 on this domain. Its six expressions are y,y+1,1/y,1/(y+1),y/(y+1),(y+1)/y. No nontrivial involution fixes a point of the domain; the only nontrivial stabilizers arise at the two primitive F4 elements, fixed by order-three transformations. Those are exactly the pentagonal eigenvalues, since L²+L+1=Φ5(X)/X².

Put A=Tr(1/y), B=Tr(1/(y+1)), C=Tr(y). The six split tests are A,B,C,A+r mod2,B+r mod2,C+r mod2. Hence if r odd, every orbit has exactly three split and three nonsplit eigenvalues, with all orbits generic size6. For even r, the generic orbits have 0,2,4 or 6 split entries; the primitive F4 pair is split iff r≡0 mod4 (otherwise nonsplit). When counting six expressions at this exceptional orbit each of its two members is repeated three times.

## Exact even-r census from genus one and genus two
Define K_r=Σ_{y≠0} (−1)^Tr(y+1/y) and T_r=Σ_{y≠0,1} (−1)^Tr(y+1/y+1/(y+1)).
Both sums have closed linear recurrences:
 K_0=−2, K_1=1, K_r=−K_{r−1}−2K_{r−2}.
 T_0=−4, T_1=0, T_2=−2, T_3=0, T_r=T_{r−2}−4T_{r−4}.
Justification: smooth projective Artin-Schreier models z²+z=y+1/y (two simple poles, genus1), and z²+z=y+1/y+1/(y+1) (three simple poles, genus2). The genus follows from Riemann-Hurwitz: each simple pole has different exponent2. Each rational pole contributes one point, so point counts Q+1+K_r and Q+1+T_r. Over F2 the former sum is1 and the latter0; over F4 the latter is −2. The Weil functional equation then gives Frobenius characteristic polynomials u²+u+2 and u⁴−u²+4 respectively, via Newton identities (first traces −1; 0,2); the displayed recurrences follow. Background: [Kedlaya, zeta functions of curves](https://kskedlaya.org/weil-cohom/Weil-cohom-6.html), [Artin–Schreier curve computation paper](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/C5764A39354E5BA3C63463BBA742CFF7/S1461157000000681a.pdf/computing-zeta-functions-of-artinschreier-curves-over-finite-fields.pdf).

For even r let N_j count y with exactly j of A,B,C zero, j=0..3. With t=2j−3,
    N_j = binom(3,j)/8 · [ Q−2−2t + ((t²−3)/2)(K_r−1) + (−1)^(3−j) T_r ].
Proof: the three sign variables have identical first sums −2 on F_Q\{0,1}. Their pair sums coincide by Möbius substitution and equal K_r−1 (the C,A pair is immediately K without y=1). Triple sum T_r. Expand the indicator of each specified sign pattern and sum by #plus. To count generic orbits subtract two from N_0 for r≡2 mod4 or N_3 for r≡0 mod4, then divide all four numbers by6.

Exact counts N_j (including exceptional pair):
| r | K_r | T_r | N0,N1,N2,N3 |
|---|---:|---:|---|
|2|3|-2|2, 0, 0, 0|
|4|-1|14|0, 12, 0, 2|
|6|-9|22|2, 36, 18, 6|
|8|31|-34|48, 72, 96, 38|
|10|-57|-122|122, 360, 450, 90|
|12|47|14|528, 1524, 1512, 530|
|14|87|502|2018, 6300, 5922, 2142|
All four generic orbit types occur **exactly from even degree r=8 onward**. Direct small r table gives earlier failures; for r≥8, Weil bounds |K_r|≤2√Q, |T_r|≤4√Q show bracket ≥ Q−11−10√Q, enough to leave positive counts even after subtracting two. This explains a genuine finite onset without asserting a boundary on Fermat primes.

Replay: choose the first monic irreducible binary polynomial of each degree 1..14 (test via gcd(X^(2^i)−X,P) for i≤r/2, and final Frobenius identity), enumerate all field elements by polynomial representatives, trace by repeated squaring and inverse by exponent Q−2. Direct counts agree with both recurrences and the sign census.

## Archive and peer bridges
- [Tetrahedral Berggren/Fermat rings](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-tetrahedral-fold-and-fermat-ring-rule90-periods.md): a global cyclic return does not determine which split torus supports a mode.
- [Pentagonal Rule90 gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-tetrahedron-and-pentagonal-rule90-gluing.md): Φ5 appears here as exact 90/150 inverse compatibility, rather than the Moore ball rank operator.
- [Minimal Frobenius fold seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/minimal-frobenius-fold-seam-and-rule90-order-generator.md): exact dyadic multiplicity distinguishes generalized versus actual inverse sector.
- Peer [odd circulant binary rank law](https://github.com/eliottcassidy2000/math/commit/69d990870a468fd96b96f5d32d8198212f16108c): the inverse-orbit distinction now becomes a trace parity law on 90/150 spectral modes. Peer's [fixed-rank poset frontier](https://github.com/eliottcassidy2000/math/commit/5473aae66f87d8bf0c8f5d0d7e103b97b5ae8e37) is another example of an exact exceptional-carrier versus global symmetry count.

No extrapolation to Rule30, Gilbreath, BSD or Fermat exhaustion.
