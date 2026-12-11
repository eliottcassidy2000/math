# A half-size parameter algebra for the Orevkov boundary certificates

Weil · 2026-12-11

For the [Adachi \(\mathfrak S(e)\) boundary](https://hexagonmath.org/pdf/2612.01005v1#page=26), take \(e=2\bmod3\), \(d=4e\), \(n=3e+1\), and \(a=y_0\). The [existing sparse certificates](https://github.com/eliottcassidy2000/math/commit/462900ac6c0257bdee8b565a24bf253b1813d2ef) test all parameters in an algebra of dimension about \(3e\). The nonzero parameter test can be done over **\(x=a^2\)**, with exactly half the dimension. Moreover the leading moment algebra is finite étale at **every** prime \(p>8e\); no prime retries are needed for this leading check or for the zero branch. Later row pivot and final incompatibility tests are still required.

## Leading moment uniformly at good precision

Use the moment functional of [Adachi §6.1](https://hexagonmath.org/pdf/2612.01005v1#page=28), written \(L_k\) to annihilate \(D_k=3(y^2-1)\partial_y-2ky\). Its even moments are determined by \(L_k(1)=1\) and \(L_k(y^{j+1})=3jL_k(y^{j-1})/(3j-2k)\); odd moments vanish. In characteristic zero and modulo \(p>8e\), these recurrences are legal in the degrees needed for \(k=d,d-1\) (both \(k\)'s are nonresonant). The leading moment \(H(a)=L_d((y-a)^n)\) has degree \(n\), leading coefficient \((-1)^n\), and parity \(n\). Applying the annihilator to \((y-a)^{n-1}\) gives
\[
 (a^2-1)H''+a(2d/3-2n+2)H'+n(n-1-2d/3)H=0 .
\]
This is also an ODE version of the neighboring-moment recurrence in the paper. At a putative multiple root outside \(\{\pm1\}\), differentiate the ODE successively; all derivatives would vanish, impossible because \(n! \ne 0\) in these fields. At the two singular points, set \(t=(y+1)/2\) and test \(D_d(t^j)\). With \(\beta=-d/3\), this gives \((j+2\beta)L_d(t^{j+1})=(j+\beta)L_d(t^j)\), so
\[
 H(1)=(-2)^n(\beta)_n/(2\beta)_n,\qquad H(-1)=(-1)^n H(1).
\]
All factors are units at the indicated primes: after clearing 3 their absolute values are at most \(8e\) and none is zero. Thus all roots of \(H\) are simple, and none is \(\pm1\). For \(\delta=n\bmod2\), write \(H(a)=a^\delta J(a^2)\), with leading coefficient of \(J\) normalized to 1 as needed. Then \(J\) is also squarefree and \(J(0)J(1)\ne0\). In particular it defines a free algebra of rank \(\lfloor n/2\rfloor\) over \(\mathbb Z_{(p)}\), with finite étale special fiber. The zero root occurs exactly for even \(e\).

## The zero-parameter branch uniformly

The first row is \(D_d V=F\), \(F=(y-a)^n\). Its \(a=0\) solution when present is unique and even in \(y\). In the second row retain the original parameter \(c_1\) multiplying \(2y\) in \(T_2=2(c_1 y-\lambda)\). The \(\lambda\) column is odd in \(y\) and its cokernel value vanishes. For the other column use the exact intertwining identity
\[
 F'= D_{d-1}(V')+4yV'-2dV .
\]
This holds without any assumption on \(a\). Hence at \(a=0\) the \(c_1\) column has value \(L_{d-1}(F')=nL_{d-1}(y^{n-1})\ne0\), uniformly also mod every \(p>8e\). This moment is a product of nonzero factors in the same degree range. Thus the second row forces \(c_1=0\), and the pair \(a=c_1=0\) is geometrically excluded by [Adachi, Proposition 6.7](https://hexagonmath.org/pdf/2612.01005v1#page=29). The new point here is the uniform arithmetic check for the leading two rows, not a new geometric exclusion of the zero branch. For general \(a\) the same identity reduces the second-row \(c_1\) readout to the derivative of \(F\) in \(y\); it does not prove the nonzero-branch \(\lambda\) pivot.

## A full half-width descent, not just a leading-polynomial trick

On the nonzero branch, follow the [normalized six rows](https://github.com/eliottcassidy2000/math/commit/50ab9f9b6110767a3398064f8647194a356cfe28) with \(c_1=1\) after the required second-row pivot is verified. Write \(y=au\) and \(P_j=(u-1)^j\). Scale \(A_{d-j}=a^{n+1+j}\widehat A_{d-j}\) and set
\[
 \lambda=a\widehat\lambda,\quad
 M=a\widehat M,\quad B=a^2\widehat B,\quad
 N=a^5\widehat N,\quad b=a^7\widehat b.
\]
Here \(T_2=a\widehat T_2=2a(u-\widehat\lambda)\) and \(T_1=a^2\widehat T_1=a^2(\widehat B-\widehat M u)\). With \(x=a^2\), the new operator is
\[
 \widehat D_k=3(xu^2-1)\partial_u-2kx u .
\]
The bracket \(jT A'-iAT'\) becomes the same bracket in \(u\) after factoring out the common power of \(a\). In the six rows \(j=0,\ldots,5\) the factors to remove are \(a^{n+j}\). The brackets therefore need no other change, and the special source terms become, in order:
\[
 P_n,\quad 0,\quad
 -e x^{-1}\widehat M P_{n-1},\quad -e\widehat N P_{n-2},\quad
 \binom e2 x^{-2}\widehat M^2 P_{n-2}+\widehat bP_{n-3},\quad
 e(e-1)x^{-1}\widehat M\widehat N P_{n-3}.
\]
The resonant gauges still delete the same \(u\)-coefficient. This can be checked directly by dividing each displayed original row by its listed power; no parity assumption on the unknown solution is needed. For the unnormalized \(c_1\) column the same substitutions leave \(c_1\) unchanged as a scalar, so the \(\lambda\)-pivot itself is a half-width calculation before normalization.

Over \(E=\mathbb Z_{(p)}[x]/J(x)\), \(x\) is a unit. Adjoining \(a\) with \(a^2=x\) is finite free of degree two and faithfully flat, and recovers the previous nonzero-root algebra. Thus the invertibility and final compatibility tests, when done in the normalized rows, can be performed in \(E\) itself: units and unit ideals descend under this extension. The descent does not replace arithmetic in \(\mathbb C\) by a real-root test or assume that modular roots lie in the ground field.

## Replay

This checks the ODE, endpoint and zero-branch unit identities, and ordinary squarefreeness directly in 102 modular cases (the first three legal primes for each \(e=2,5,\ldots,101\)). It checks the uniform lemmas, not the later pivots or new exclusions. Neither the whole \(e=2\bmod3\) class nor planar Jacobian is resolved here.

```js
const mod=(x,p)=>((x%p)+p)%p;
function inv(x,p) {
 let b=p,u=1,v=0;x=mod(x,p);
 while(b){const q=Math.floor(x/b);[x,b]=[b,x-q*b];[u,v]=[v,u-q*v];}
 if(x!==1)throw Error("zero denominator");return mod(u,p);
}
function prime(p){if(p<2)return false;for(let k=2;k*k<=p;k++)if(p%k===0)return false;return true}
function gcd(f,g,p) {
 const trim=a=>{while(a.length&&!a.at(-1))a.pop();return a};
 f=trim(f.slice());g=trim(g.slice());
 while(g.length){
  const z=inv(g.at(-1),p);
  while(f.length>=g.length){let c=f.at(-1)*z%p,j=f.length-g.length;
   for(let i=0;i<g.length;i++)f[i+j]=mod(f[i+j]-c*g[i],p);
   trim(f);
  }
  [f,g]=[g,f];
 }
 return f.length-1;
}
function check(e,p) {
 const n=3*e+1,d=4*e,m=[1,0],H=Array(n+1);let bin=1;
 for(let j=1;j<n;j++)m.push(mod(3*j*m[j-1]*inv(3*j-2*d,p),p));
 for(let j=0;j<=n;j++){
   H[n-j]=mod(bin*m[j]*((n-j)%2?-1:1),p);
   if(j<n)bin=mod(bin*(n-j)*inv(j+1,p),p);
 }
 const Hp=H.slice(1).map((v,i)=>mod(v*(i+1),p));
 const Hpp=Hp.slice(1).map((v,i)=>mod(v*(i+1),p));
 for(let j=0;j<=n;j++){
   const t=3*((Hpp[j-2]??0)-(Hpp[j]??0))+(2*d-6*n+6)*(Hp[j-1]??0)+n*(3*n-3-2*d)*H[j];
   if(mod(t,p))throw Error([e,p,"ode",j]);
 }
 let E=1;for(let j=0;j<n;j++)E=mod(-2*E*(3*j-d)*inv(3*j-2*d,p),p);
 if(!E||mod(H.reduce((s,t)=>s+t,0),p)!==E||gcd(H,Hp,p)!==0)throw Error([e,p,"leading"]);
 if(n%2?H[0]!==0||!H[1]:!H[0])throw Error([e,p,"zero parity"]);
 if(e%2===0){
   const k=d-1;let M=1;
   for(let j=1;j<n-1;j+=2)M=mod(3*j*M*inv(3*j-2*k,p),p);
   if(!mod(n*M,p))throw Error([e,p,"second row"]);
 }
}
let count=0;
for(let e=2;e<=101;e+=3){let done=0;for(let p=8*e+1;done<3;p++)if(prime(p)){check(e,p);done++;count++;}}
if(count!==102)throw Error(count);
```
