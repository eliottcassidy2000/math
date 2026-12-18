# Exponent 146: four ideal targets and one shared ternary phase

[Hardy's all-modulus test](https://github.com/eliottcassidy2000/math/blob/4b3079629aa56e6d4b9048341b6a16960aabd176/research/hardy-collatz-square-146-all-modulus-receipt.md) did not settle the integral word. Set C=2^146, D=(C+3)/7 and N=(47C+253)/63. The exact norm with both cycle-root marks is
```
X²−D Y²=N;    2^76 | X,    9 | Y,    Y²=1 mod 7.
```
The mod-7 condition matters: the norm itself allows Y=0 mod 7. For X=2^76 Z reconstruct
```
x0=(16Y²−9)/63,   x4=(9Y²+47)/112,    x5=36 Z²−x4.
```
The mod-9 and mod-7 conditions give the integer divisions by odd factors, and the norm gives Y²≡25 mod 32, so x4,x5 are both odd. The equality C(4032Z²−9Y²−47)=27Y²+253 gives (3x4+1)=Cx5. The relation x4=(81x0+119)/256 with x4 odd fixes x0 mod 512; replay at 185→139→209→157→59 checks the exact first four exponents (2,1,2,3) on that class. The marked sums are (2Y/3)² and (6Z)². Conversely elimination on that word with both roots divisible by six gives this norm and pins. For sufficiency one needs the recovered sites positive, which holds for large enough |X|,|Y| from a pin-preserving norm-one unit orbit. This concerns a segment, not cycle closure.

## Compact norm targets

D=181·160117·439708952144660222372920943482895053 and N=411958286153·5074969037407·31830981909558031157 are squarefree. Each prime of N splits, so up to conjugation the only targets are ideals (N,√D−r) with r equal to one of:
```
19864875211981768429071999560028602345168385
51760969264369690705413674519760419742836116
21970664598113189825082017683696714185871026
53866758650501112101423692643428531583538757
```
The local roots in N-factor order are 240389290476, 252979738398, 18591439055508903163; vary the first two signs and keep the third. Ordinary principality is not sufficient: the generator needs norm +N and must land in the marked unit orbit.

## A two-row, three-column phase test

Modulo 9, the two split evaluations of X+Y√D are X±Y since D≡1 mod 9. Their product is 1. Modulo 7 they are X±2Y, product 4, so dividing each by 2 normalizes to product 1. In either group (order six), squaring kills only the choice of scalar sign. Thus the mod-9 pin is the identity in the quotient of order three, while the mod-7 pin is **nonidentity**. This gives a particularly small shared clock: for a positive-norm generator α and a norm-one unit η, let z₉(α)=(X+Y)² mod 9 and z₇(α)=((X+2Y)/2)² mod 7; for η omit division by 2 at 7. Test the same n∈{0,1,2} via
```
z9(α) z9(η)^n = 1,     z7(α) z7(η)^n != 1 .
```
If both local unit phases are nontrivial, there is just one n allowed by the first row, and the second either vetoes that very n or adds no further restriction. These two mod-3 phase choices cannot be treated as independent. If a compact generator is already known, the dyadic search can proceed within each surviving n with powers of η³: η³ is integral in the sqrt(D) suborder (maximal order mod 2 is F₄), and its sqrt(D) coefficient is divisible by 4. Each squaring raises that valuation by one. Thus the 2^76 pin uses at most 74 binary lifts and does not need a phase scan of size 3·2^74.

## Certificate data

For a row n:a;p₁,…, verify that the listed prime factors multiply to n−1, a^(n−1)=1 mod n, and gcd(a^((n−1)/pᵢ)−1,n)=1 for each listed prime. Trial-divide below 200,000; the rows supply all remaining primality steps. This proves the stated factorizations and the finite number of ideal targets. It does not prove any of them principal or nonprincipal.
```
9751909: 6; 2,2,3,23,89,397
9777569: 3; 2,2,2,2,2,61,5009
18561307: 2; 2,3,89,34759
23428019: 2; 2,1667,7027
958201763: 2; 2,7,7,9777569
439708952144660222372920943482895053: 14; 2,2,3,47,18561307,11156183897,3764974032793717
11156183897: 5; 2,2,2,11,13,9751909
3764974032793717: 2; 2,2,3,313747836066143
313747836066143: 5; 2,53,3089,958201763
411958286153: 3; 2,2,2,7,7356397967
7356397967: 7; 2,157,23428019
5074969037407: 3; 2,3,31,27284779771
27284779771: 3; 2,3,5,173,277,18979
31830981909558031157: 2; 2,2,11,181,3996858602405579
3996858602405579: 6; 2,7,13,73,1151,1493,175061
```
