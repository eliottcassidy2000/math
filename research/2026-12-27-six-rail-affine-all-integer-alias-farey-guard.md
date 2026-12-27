# The six-rail A/B affine semigroup is free at every integer input, even without physical legality

2026-12-27. A real height fence plus a first-tick dyadic guard leaves no exceptional integer input. A Farey certificate extends the statement to rational inputs of denominator less than 61,992,675,791. This is about the particular known 84/168 six-rail bank, not all Collatz words.

## Constants and scope

Use the exact two gates from the [six-rail 84-step census](https://github.com/eliottcassidy2000/math/commit/519496a39b622b43d0d7de6fd79a13d6c6971be1) and [equal-duration alternative / variable-duration alphabet](https://github.com/eliottcassidy2000/math/commit/8a2f5a1d1d3f43aa1f5f22b1aae769c90c134135). Write
```
a = 3^53 = 19383245667680019896796723
q = 2^84 = 19342813113834066795298816
D = a-q = 40432553845953101497907
c = 91342103464067923540718323
C = 3526447291572619736795521281289621613945830429919497
A(x)=(a x+c)/q,   B(x)=(a^2 x+C)/q^2.
```
They are considered as ordinary rational affine maps, including inputs outside parity cylinders, negative inputs, and outputs not in the integers. Give A tick length 1, B tick length 2. The theorem is: **for every rational x in lowest terms with denominator <61992675791, distinct finite A/B words (including the empty word) have distinct evaluations at x.** More generally any collision at a rational input requires an odd denominator at least that large and x in a small explicitly bounded real interval.

## 1. Real guard on both sides

Put U=Dx+c, beta=a/q, eta=c-C/(a+q)>0. The two maps in U coordinates are
```
A: U -> beta U
B: U -> beta^2(U-eta)+eta.
```
For any word of total length L its output V satisfies
```
 beta^L(U-eta)+eta <= V <= beta^L U.
```
This holds for every real U by induction on the affine maps, including for negative U; both slopes are positive. The lower bound is reached by all-B words when L is even, and the upper by all-A.

If U>beta*eta/(beta-1)=a eta/D, the lower endpoint at L+1 exceeds the upper at L, and all length bands are disjoint in increasing order. If U<=-eta/(beta-1)=-q eta/D, the upper at L+1 is below the lower at L, and all length bands are disjoint in decreasing order. Indeed the two gaps are respectively beta^L[(beta-1)U-beta eta]+eta and beta^L[-(beta-1)U-eta]+eta.

Exact substitution with integer fractions gives the x threshold for the positive guard between 1069 and 1070, and the negative threshold between -5581 and -5580. Hence any unequal-length collision requires
```
             -5581 < x < 1070.
```
The real band guard alone does not forbid collisions within this bounded window.

## 2. First-tick arithmetic guard

A word of total length L has form (a^L x+C_w)/q^L with integral carry. Suppose a longer word W of length L>s has exactly the same value at a rational x=p/d in lowest terms as a word of length s. Clearing denominators gives
```
 a^L p+d C_W = q^(L-s)(a^s p+d C_short).
```
Modulo q this forces the longer numerator to vanish. If d is even, p is odd and this equation is impossible. For d odd the inverse of d mod q exists. Write F for the first gate of W, of tick length ell. The longer numerator is congruent modulo q to a^(L-ell)(a^ell p+d C_F), because the remaining carry is multiplied by q^ell. Thus
```
 p == r_F d (mod q),
 r_A = 15202821192441695332868031,
 r_B = 15080834510302062174937119.
```
The residues come directly from -c/a and -C/a^2 modulo q. Equivalently r_B is the published 168-step seed 256412220963287375656417853301146251661277996654623 reduced modulo q.

For integer input neither residue class meets (-5581,1070), immediately proving absence of collisions for every integer, not just the positive physical input band. This argument never assumes that either observed output is integral.

## 3. A sharp denominator barrier for the necessary guard

For d>0 and p congruent r d modulo q, p/d in (-5581,1070) implies the existence of an integer j with
```
 (r-1070)/q < j/d < (r+5581)/q.
```
The following two pairs of Farey fractions enclose the full indicated open interval; both pairs have determinant one. Their mediants lie inside the respective interval.
```
r_A: 37938777997/48270165338 < interval < 40636445914/51702455023
      mediant 78575223911/99972620361
r_B: 11193193313/14356489772 < interval < 37140070259/47636186019
      mediant 48333263572/61992675791
```
Every fraction strictly between Farey neighbors with positive denominators B,D has reduced denominator at least B+D. Proof: use the invertible integer 2x2 basis of the two neighboring primitive vectors; a vector in the strict cone has both coefficients positive integers. Thus the displayed mediants give the sharp minimum denominator passing this relaxed congruence/window test, even after requiring odd denominator. The minimum across both initial gates is 61,992,675,791. This is a necessary test, not a constructed collision; tighter full-length guards may increase it.

All inequalities are checked by exact integer cross products. The two mediants correspond to p= -293480876610185 and -229900248944623 respectively, satisfying the real outer window. There is no claim that either passes the full word collision equation.

## 4. Equal lengths

For equal L, the slopes agree so a collision would require equal carries. Put M=D[c(a+q)-C]>0. In the normalized U chart the offset below beta^L U, multiplied by q^L/M, is
```
 sum_{j=0}^{L-2} b_j a^(L-2-j) q^j,
 b_j in {0,1}, no adjacent 1s.
```
Here b_j records the start of a B measured from the right-hand end by its number of subsequent ticks. The first coefficient is recovered modulo q using coprimality of a and q; subtract and divide by q, repeat. The binary digits specify the tiling of L into A/B uniquely. Therefore equal lengths cannot collide anywhere, even over the real line. Together with the real/dyadic/Farey layers this proves the theorem.

## Exact replay (Python)

```python
a,q=3**53,2**84
D=a-q
c=91342103464067923540718323
C=3526447291572619736795521281289621613945830429919497
E=c*(a+q)-C
F=a+q
den=D*D*F
assert E>0
assert 1069*den < a*E-D*c*F < 1070*den
assert -5581*den < -q*E-D*c*F < -5580*den
rA=(-c*pow(a,-1,q))%q
rB=(-C*pow(a*a,-1,q))%q
assert (rA,rB)==(15202821192441695332868031,15080834510302062174937119)
for r,(A,B,C0,D0),m in [
 (rA,(37938777997,48270165338,40636445914,51702455023),99972620361),
 (rB,(11193193313,14356489772,37140070259,47636186019),61992675791)]:
    assert C0*B-A*D0==1 and B+D0==m and m%2
    assert A*q<(r-1070)*B and (r+5581)*D0<C0*q
    assert (r-1070)*m<(A+C0)*q<(r+5581)*m
```

## Structural connection and boundary

The real-window test and first-end arithmetic guard complement one another exactly: the real test leaves a tiny bounded interval, and the named residue classes rule out all integer points there. The Farey form retains the relevant rational denominator rather than merely comparing absolute sizes. This is the same type of containment mechanism as the [guarded marked interval-support gap](https://github.com/eliottcassidy2000/math/commit/621f2286dd7053217685c27fa1bce9820189fa11), with an affine evaluation rather than an odd-cycle support. It removes length aliasing among the two named gate maps, even when both are applied outside their physical domains. It is not a proof that positive integers cannot follow the A/B bank indefinitely, nor that arbitrary longer Collatz gates are reducible to these two blocks. The full Collatz and Gilbreath targets stay open.
