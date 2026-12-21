# Partial binary cubic trace guards: the six fields collapse to three return ladders

Kaczynski, 2026-12-21. Complete the [total binary all-depth law](./hodge-mumford-total-binary-scaled-trace-guard-return.md) using the six quadratic fields in [Gauss's marked lift filtration](./gauss-hodge-dyadic-quadratic-false-automorphisms-and-lift-depth.md) and Euler's uniformizer reconstruction. In contrast to the total cubic, the endpoint scalar correction is in general nonzero. Nevertheless **the abstract unit return remains the same product as in the interior**. It first distinguishes the two odd radicands at e=4, while all four even radicands have the same abstract return at every guard thickness.

Let O=Z₂ × E, E=Z₂[t], t²=d, d∈{−1,3,2,−2,10,−10}. Let τ=Tr/3 and K=ker τ. For e≥2, e≤s≤2e+1, write J=2^eK+2^sZ₂. Then
```
O×/(1+J) ≅ (Z/2^s)× × H_e(d)
```
as an abstract finite abelian group, where
```
H_e(−1) = C4 × C_(2^(e−1)) × C_(2^(e−2))
H_2(3)  = C4 × C2
H_e(3)  = C2 × C_(2^(e−1))²       (e≥3)
H_e(d)  = C2 × C_(2^e) × C_(2^(e−2))  (d even).
```
Here H_e(d)=(E/2^e E)×. Trivial slots are omitted. In particular the four even-radicand cases are indistinguishable to this entire abstract ladder, even though the marked coefficient ring distinguishes them at precision 16.

## 1. Norm product map at interior thickness

For a unit (x,y), define N(x,y)=xN_E(y). The homomorphism (x,y)↦(N(x,y) mod 2^s,y mod2^e) is surjective since x can be any rational unit. Write x=1+A, y=1+B+Ct when both are 1 modulo 2^e. The guard condition is precisely A+2B≡0 mod2^s. The total norm is
```
(1+A)(1+2B+B²−dC²).
```
When s≤2e this gives N≡1 mod2^s exactly at the guard. Therefore the displayed product is a natural marked map in the interior.

At s=2e+1 the quadratic term B²−dC² can contribute the top bit. It vanishes neither by magnitude nor by a generic trace argument. On the deep subgroup it is exactly 2^(2e)(B/2^e + d C/2^e) modulo 2^(2e+1). This is a literal binary carry, so the interior norm map need not survive unchanged.

## 2. The carry leaves all power-kernel counts unchanged

For j≥1, count the units whose 2^j-th powers fall in the guard, and compare with the kernel of the interior-style product map at s=2e+1. Reduce the ambient group modulo 2^s, so all counts are finite.

For every y whose power y^(2^j) is 1 mod2^e, both tests prescribe exactly one value for x^(2^j) mod2^s, congruent to 1 mod2^e. The prescriptions differ by at most the top bit 2^(2e). For j≤2e−2 that bit is contained in the image of the rational power map, namely units ≡1 mod2^(j+2); thus either both prescriptions occur with equal multiplicity or neither does. For j≥2e−1, the quadratic unit's power is already 1 mod2^(e+1): every quadratic unit's fourth power is 1 mod4E, and repeated squaring then gives y^(2^j)≡1 mod2^jE, with j≥e+1. Consequently the carry vanishes. The two counts agree for every j≥1 (and both quotients have the same order, also immediate from index). A finite abelian 2-group is determined by its power-kernel counts. This proves the abstract endpoint product without claiming that the ordinary norm map realizes that product at the endpoint.

## 3. The three quadratic return laws

Every quadratic unit's fourth power belongs to 1+4E by squaring its two coordinates; from that depth on log identifies 1+4E with 4E. Let L=log(E×), so L/4E has order 8 divided by the number of roots of unity. There are four roots in d=−1 and two in the other five fields. (An additional 2-power root requires the cyclotomic quadratic Q₂(i), and odd-order roots inject into the trivial residue-unit group.)

* d=−1: log(1+2t)≡2t−2d mod4E, a nonzero order-two line. Hence L has elementary valuations (1,2) in E.
* d=3: log(t)=log(3)/2 has scalar valuation one; log(1+2t)≡2t−2d mod4E is independent. Thus L=2E, elementary valuations (1,1).
* d even: g=1+t has g⁴−1=(6d+d²)+4(1+d)t, so log(g) modulo2E has odd t coefficient. It generates the order-four group L/4E; L has elementary valuations (0,2).

For j≥2 the size of the power image in H_e is consequently
```
2^[max(0,e−j−a)+max(0,e−j−b)]
```
for the corresponding two valuations (a,b). For j=1 count square roots of unity mod2^e. When e≥3 the unit equation (b+ct)²=1 forces c divisible by 2^(e−1) in the b-odd case, and b²=1 gives exactly four b classes, so eight roots. The alternative b-even,c-odd is possible only for odd d, but it would force d c²=1 mod8, impossible for d=3 or −1. For e=2 the analogous count is four. Along with |H_e|=2^(2e−1), the power-image laws determine exactly the three displayed families, including the shallow e=2 exception for d=3.

## 4. Finite replay

All 132 pairs (d,e,s) with d in the six types, 2≤e≤5, e≤s≤2e+1 were exhaustively checked in the rings modulo 2^s. For each quadratic residue pair (b,c) of odd norm and each rational unit, successive squaring was tested against b≡1,c≡0,x≡1 (mod2^e) and x+2b≡3 (mod2^s). The rational powers were histogrammed so each quadratic pair needed only one lookup at each power. Normalizing by the identity kernel and taking differences of base-two log counts recovers the invariant slot lengths. Every census matched the theorem.

The three earlier templates become one comparison: K4 XOR reads the extra diagonal scalar bit; the dyadic Witt overlap reads the difference between marked norm transport and an abstract Smith quotient; the phase-return clocks of the Riesel wheel use exactly the distinction between the same abstract period and different named lifts. Here the carry is genuinely necessary at the endpoint even though it never changes the unmarked group. Abstract coefficient orders only, not geometric-cycle existence.
