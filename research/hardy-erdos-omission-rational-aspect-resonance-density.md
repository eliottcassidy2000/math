# An exact rational aspect ratio changes the spread-three density

In the two-sided single-omission host shared by the Erdős #600/#1033 investigations, take shore sizes b=gp,c=gq with fixed coprime positive p,q and g tending to infinity. Among 0<=a<bc, the proportion with minimum page spread three is
```
1/2 - (2 + 1[p=q])/(12 p q) + O_(p,q)(1/g).
```
Thus squares give 1/4, exact 2:1 gives 5/12, and exact 3:2 gives 17/36. This is not a generic aspect-ratio limit: e.g. the consecutive-square perturbation gives 2/3 instead.

## Resonance surface

Use [Euclid's phase regions](https://github.com/eliottcassidy2000/abstract-structures/blob/8ee89818bcc2fd12bc8b3f7912f08ffcade7a9b2/abstract-concepts/erdos-rectangular-page-spread-generic-half-density.md), or pass to the limit directly in the [closed rectangular test](https://github.com/eliottcassidy2000/math/blob/a25f03e3c7c311c0b03cf9a4b06ec03ed76b30ec/research/hardy-erdos-rectangular-omission-six-inequality-spread-classifier.md). For phases T=a/(bc), X={a/b}, Y={a/c}, width two is possible in either limiting band
```
T<min(X,Y), X+Y>1;       T>max(X,Y), X+Y<1.
```
The boundaries have zero measure in the cases below.

At an exact rational aspect, write a=j*g*p*q+i, with 0<=j<g and 0<=i<g*p*q. Then T=(j+Z)/g, X={q Z}, Y={p Z}, Z=i/(g*p*q). Thus T and Z are independently uniform in the limit. For fixed p,q, the corresponding regions in (T,Z) have finitely many piecewise linear boundaries, and the finite inequalities agree outside strips of width O_(p,q)(1/g) around them. The regular grid mesh and these strip areas give the stated O(1/g) counting error.

More generally if b/c→p/q and d=q b−p c is a fixed integer, the limit of (T,X,Y) is Haar measure on qY−pX=dT mod 1. The finite average of a Fourier character (h0,h1,h2) is exactly zero unless bc divides h0+h1 c+h2 b. For fixed frequencies, the surviving characters are exactly the multiples of (-d,-p,q), proving the Haar statement. This gives the two-band surface integral at every fixed detuning, including [Riemann's consecutive-shore surface](https://github.com/eliottcassidy2000/abstract-structures/blob/e1f9f791aa3c9ebe593a10afb6f8ac3a20bb80a5/abstract-concepts/erdos-page-spread-consecutive-shores-two-thirds.md). If |d| tends to infinity while b/c→p/q, the same Fourier test leaves no nonzero character: the half-density limit returns.

## Evaluation at zero detuning

Reflection exchanges the two bands. With X={qZ}, Y={pZ} for uniform Z, the total successful mass is 2 E[min(X,Y) 1[X+Y>1]]. By reflection its value is
```
1/2 + ( E|X+Y-1| - E|X-Y| )/2.
```
For z in [0,1], use the threshold function 1[x>z] on the unit circle. Its nonzero Fourier coefficient is c_m(z)=(exp(-2 pi i m z)-1)/(2 pi i m). The expectation of the absolute difference of two uniform variables is one minus twice the integral over z of the joint threshold exceedance. For Y and 1−Y the constant Fourier contributions are identical. The products in their difference leave only frequency pairs (p*l,-q*l) and (p*l,q*l), l nonzero, respectively. Integrating them over z gives
```
int c_(p*l)(z)c_(-q*l)(z) dz = (1+1[p=q])/(4 pi^2 p q l^2),
int c_(p*l)(z)c_( q*l)(z) dz = -1/(4 pi^2 p q l^2).
```
These manipulations follow by L^2 Fourier approximation; the paired coefficients are absolutely summable uniformly in z. Summing over l with sum_(l!=0) 1/l²=pi²/3 gives E|X+Y−1|−E|X−Y|=(2+1[p=q])/(6 p q), proving the displayed answer. Different resonance surfaces change the incidence count without changing either shore's uniform marginal. This is confined to the shared host, not an unrestricted Erdős conclusion.
