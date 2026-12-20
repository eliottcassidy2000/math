# The midpoint cut restores a fifth-order term

[Euler's all-orders parity law](https://github.com/eliottcassidy2000/math/blob/fd7c4c528499a129b12154883298cc880f7e6c88/research/euler-gilbreath-tangent-kernel-all-order-parity.md) holds when the cutoff is a tangent total and every cell in the tail is complete. Change only the cutoff to the nominal midpoint, and subtract the exact boundary contribution. The third-order term is still absent, but the fifth-order term is generally nonzero. Its coefficient is a **signed square of the switch displacement**.

Use the notation of the [fourth-order tail](https://github.com/eliottcassidy2000/math/blob/fcbf14e837b2e9c3244f4c852000d85b66a8a936/research/gilbreath-tangent-kernel-skew-and-fourth-order-tail.md): H(U)=MU−G(U), mu=dG', alpha=−s² Delta''(s)/2>0, f(U)=U^(-p). The nominal midpoint is D=s n, n=k+1/2. With an open lower endpoint, integration by parts defines the boundary-subtracted tail
```
R(D) = integral_(D,infinity) f dmu − f(D) H'_+(D) + f'(D) H(D)
     = −integral_D^infinity f'' H dU.
```
Let C be the shift coefficient in v_0=C/n+O(n^(-3)) with v=U/s−n. Then for fixed p>0,
```
R(sn) = −alpha s^(-p−1) p(p+1) [
   n^(-p−2)/(12(p+2)) + d_p n^(-p−4)
   − (C|C|/2) n^(-p−5) + O_p(n^(-p−6)) ].
```
Here, in the same notation for B_p and eta as the fourth-order note,
```
d_p = B_p/(p+4) + (p+3)/144 − 1/48 − eta/64 − (p+2)/192.
```
In the Gaussian atlas C is approximately −0.302825, so the fifth-order coefficient in R is negative. It is zero at C=0. This is an analytic model result, not a prime estimate.

## Why the half cell breaks the symmetry

Put h=1/n and weight each cost branch by (1+h v)^(-p−2). Write I(h) for the full cell integral over −1/2≤v≤1/2, J(h) for the right half of the true cell, and use I_0,J_0 for the same integrals with the switch held at zero. The branches obey H_+(−h,−v)=−H_−(h,v). Hence I_0 is odd, and J_0−I_0/2 is even, starts at h², and has no h³ term.

The slope of the weighted branch difference is 2 alpha h+O(h²) in the switching strip. The entire strip therefore subtracts alpha C² h³+O(h⁴) from I_0. It subtracts the same amount from J_0 if C>0, and nothing if C<0. If C=0 the strip contributes O(h⁷). Thus
```
J−I/2 = J_0−I_0/2 − (alpha/2) C|C| h³ + O(h⁴).
```
The coefficient of h² in J_0−I_0/2 is
```
−alpha integral_(0,1/2) [b²/2 + eta b³ + (p+2) v b²] dv,
b=1/2−v,
```
giving the three explicit subtractions in d_p. The right-half integral with the actual switch should not be analytically continued using the fixed-cut reflection without its strip correction.

## Summing the remaining cells

A full cell centered at y contributes, after dividing out the common signed factor, y^(-p−3)/12 + B_p y^(-p−5) + O(y^(-p−7)). The remainder uses Euler's full-cell parity. For either displayed power y^(-a), sum over y=n+1,n+2,... and add half the value at n. Euler–Maclaurin gives n^(1−a)/(a−1) + a n^(-a−1)/12 plus terms in steps of two powers. In particular this part cannot contribute at orders p+3 or p+5. All the fifth-order mass comes from J−I/2, proving the formula above.

## Independent strip check

Use s=alpha=1, g(z)=(z−1)²+eta(z−1)³, and p=1. The following numerically checks the signed coefficient of the strip in J−I/2 with both directions of displacement. It is only a replay of the local strip, not the proof of the full-cell tail.

```js
function run(n,eta){
 const C=-(1+eta)/8;
 const H=(v,j)=>{const d=v-j/2,N=n+j/2;return (d*d/N)*(1+eta*d/N);};
 const F=v=>H(v,-1)-H(v,1);
 let lo=-.25,hi=.25;for(let i=0;i<60;i++){const m=(lo+hi)/2;if(F(m)<0)lo=m;else hi=m;}
 const sw=(lo+hi)/2, w=v=>(1+v/n)**-3;
 let area=0;const m=4096;
 for(let i=0;i<m;i++){const v=sw*(i+.5)/m;area+=Math.abs(F(v))*w(v)*Math.abs(sw)/m;}
 const asym=(sw>0?-1:1)*area*n**3/2;
 return [n,eta,n*sw,asym,-C*Math.abs(C)/2];
}
for(const eta of [-3,0,2]) for(const n of [50,200,1000]){
 const z=run(n,eta);if(n===1000&&Math.abs(z[3]-z[4])>2e-7)throw Error(z);console.log(z);
}
```
