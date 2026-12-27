# Mixed ternary-dyadic guard raises the rational A/B alias barrier to 38,496,977,747,599

This sharpens the [all-integer/Farey guard](https://github.com/eliottcassidy2000/math/commit/d43986b73489fe819ae38a0d111a836e5c6f4d1d) using the last nonzero ternary digit as well as the first dyadic tick. Every rational input with reduced denominator below 38496977747599 has distinct evaluations for all distinct finite words of the same named six-rail A/B alphabet, regardless of legality. Every nonnegative rational input with denominator coprime to 3 is also free of collisions, without a height restriction.

Use the preceding a,q,D,c,C, U=Dx+c, eta, M=D[c(a+q)-C]. Exact division gives v_3(M)=10 and D a 3-adic unit. For a word of L ticks, the normalized offset polynomial is R_L=sum b_j a^(L-2-j)q^j, with binary nonadjacent digits. If outputs of lengths L=s+e and s coincide, then
```
 a^s(a^e-q^e)U=M(R_L-q^e R_s).
```
The right difference is a signed digit polynomial with coefficients -1,0,1 in homogeneous total degree L-2. If nonzero, its 3-valuation is exactly 53i for some 0<=i<=L-2, by its smallest nonzero a-power. Thus
```
 v_3(U)=10+53(i-s) <= 10+53(e-2).
```
A zero difference forces U=0, already a rational fixed point of the A map; it is handled by the same divisibility condition below.

Let x=p/d be reduced. If 3 divides d, v_3(U)=-v_3(d); in the nonzero case the valuation congruence forces v_3(d)>=43. Such denominators are at least 3^43=328256967394537077627. If 3 does not divide d, v_3(U)>=0 (or U=0). Hence e>=2 even for physically illegal words. For nonzero U its valuation must be 10 mod53, which in particular gives Dp+cd=0 mod3^10. The zero U case satisfies this congruence too and has reduced denominator D/gcd(D,c), a huge odd integer coprime to 3.

The real band comparison for length difference e>=2 is stronger than the previous adjacent-length test:
```
 -eta/(beta^2-1) < U < beta^2 eta/(beta^2-1).
```
It follows by comparing shorter upper/longer lower (positive end) and shorter lower/longer upper (negative end); for larger gap e the allowed interval only shrinks. Exact endpoints in x coordinates are approximately -3918.307743 and -592.994133, so necessarily -3919<x<-592. In particular all nonnegative rational x with denominator coprime to 3 are excluded from any collision; if U=0 then x<0 anyway.

As earlier, 2 divides d is impossible. For the remaining gcd(d,6)=1, combine the first-gate residues modulo q with p=39328 d mod59049 (solving Dp+cd=0 mod3^10). The new modulus Q=q*3^10=1142173771558787810195599785984 has residues
```
R_A=457878932038758636806851141567
R_B=753939907572420723542536888351.
```
Thus -3919<p/d<-592 forces a fraction j/d in [(R+592)/Q,(R+3919)/Q]. Farey-neighbor certificates for these closed enclosing intervals:
```
A: 493836979226/1231870709985 < interval < 14445139766323/36033236327629
B: 8054120617147/12201510000308 < interval < 12157796355601/18418332784681.
```
Both determinants are one. Any j/d inside is a positive integral combination u,v of the neighboring vectors. For A the least possible denominator (u=v=1) is 37265107037614, even. The next denominator is 38496977747599 (u=2,v=1), coprime to 6. For B the first is 30619842784989, divisible by 3; the next possible denominator is 42821352785297 (u=2,v=1). Therefore any collision of denominator coprime to 6 needs d>=38496977747599; the other denominator cases were already excluded or much larger. Same-length injectivity follows from the digit peel in the earlier proof. This barrier is sharp for the combined *necessary* CRT and relaxed-window test: first-gate A, p=-96953278335205967, d=38496977747599 passes it, including exact valuation v_3(Dp+cd)=10. No collision at that candidate is asserted.

Exact verification:
```python
from math import gcd
a,q=3**53,2**84
D=a-q;c=91342103464067923540718323
C=3526447291572619736795521281289621613945830429919497
E=c*(a+q)-C; F=a+q; M=D*E
assert M%3**10==0 and M%3**11!=0
den=D*F*(a*a-q*q)
assert -3919*den < -q*q*E-c*F*(a*a-q*q) < -3918*den
assert -593*den < a*a*E-c*F*(a*a-q*q) < -592*den
Z=3**10; Q=q*Z
r3=(-c*pow(D,-1,Z))%Z
assert r3==39328
for r,R,A,B,C0,D0 in [
 ((-c*pow(a,-1,q))%q,457878932038758636806851141567,
  493836979226,1231870709985,14445139766323,36033236327629),
 ((-C*pow(a*a,-1,q))%q,753939907572420723542536888351,
  8054120617147,12201510000308,12157796355601,18418332784681)]:
    assert R==r+q*((r3-r)*pow(q,-1,Z)%Z)
    assert C0*B-A*D0==1
    assert A*Q<(R+592)*B and (R+3919)*D0<C0*Q
    assert gcd(B+D0,6)>1
    assert B+D0+min(B,D0)>=38496977747599
p,d=-96953278335205967,38496977747599
assert -3919*d<p<-592*d and gcd(p,d)==gcd(d,6)==1
assert (p-457878932038758636806851141567*d)%Q==0
assert (D*p+c*d)%3**10==0 and (D*p+c*d)%3**11!=0
```

The obstruction is the joint use of a real band, exact first-tick dyadic class, and last signed ternary digit. None implies eventual Collatz descent, or excludes rational collisions with larger denominators. It uses only the named two gates; it does not assume anything about the undiscovered longer bank.
