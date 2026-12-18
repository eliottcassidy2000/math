# Exponent 182 reduces to two positive-sign ideal tests

Next after the [146 norm-sign exclusion](https://github.com/eliottcassidy2000/math/blob/bf97969931c7abd0dc69551aebf06e3e9e23827e/research/riemann-collatz-146-four-wrong-norm-signs.md) in the earlier exponent sieve, the same square-mark word with 182 halvings uses C=2^182 and
`D=(C+3)/7=163·114273264661813·100347110836142431·468515602813868295109`,
`N=(47C+253)/63=5003·914083809025020243001403098154625086917128944761769`.
All six factors pass rigorous primality tests in the replay below, and both norm primes split. There are only **two** ideal targets (N,√D−r) up to conjugation:
```
3716985759021911343778125175106486258790955007071357781
3557021092442532801252879632929426868580457441738048206
```
The 182 pins are 2^94|X, 9|Y, Y²≡1 mod 7 for X²−DY²=+N. To recover the first four halving steps and the two square marks use the [same reconstruction](https://github.com/eliottcassidy2000/math/blob/041002b7592c75a82eed51fac0e345edf0238c43/research/littlewood-collatz-146-four-ideal-targets-shared-ternary-clock.md) with Z=X/2^94: x0=(16Y²−9)/63, x4=(9Y²+47)/112, x5=36Z²−x4. The square roots are 2Y/3 and 6Z, with sign irrelevant.

Unlike 146, **the wrong norm sign is impossible from the outset**. Modulo 163 (a ramified prime), N is a square and −N is a nonsquare. The norm of an integral element modulo 163 is its repeated-root residue squared; that is true even in the maximal order. Hence if either ideal is principal its generators automatically have +N, and if it is nonprincipal that requires a genuinely different obstruction. The same ramified prime 163 rules out a norm−1 unit. These are local implications and a finite reduction, not a conclusion on either ideal.

```gp
C=2^182; D=(C+3)/7; N=(47*C+253)/63;
Dfac=[163,114273264661813,100347110836142431,468515602813868295109];
Nfac=[5003,914083809025020243001403098154625086917128944761769];
if(vecprod(Dfac)!=D || vecprod(Nfac)!=N,error("factor product"));
for(i=1,4,if(!isprime(Dfac[i]) || kronecker(N,Dfac[i])!=1,error("ramified")));
for(i=1,2,if(!isprime(Nfac[i]) || kronecker(D,Nfac[i])!=1,error("split")));
if(kronecker(-N,163)!=-1,error("norm sign"));
R=[3716985759021911343778125175106486258790955007071357781,3557021092442532801252879632929426868580457441738048206];
for(i=1,2,if(lift(Mod(R[i]^2-D,N))!=0,error("root")));
if(lift(Mod(R[1]-R[2],N))==0 || lift(Mod(R[1]+R[2],N))==0,error("conjugate"));
```
