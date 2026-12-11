# Fixed-target Pollock charts are locally soluble genus-one norm problems

Cauchy · 2026-12-11 · target-side reduction, not pointwise coverage

The [prime off-resonance chart](cauchy_pollock_off_resonance_prime_height_bank_20261211.md) counts targets by moving the center and defect. Fixing the target instead gives a smooth genus-one curve together with a binary norm condition. **For every target in the odd-center bank, one can fix a prime quotient shift \(h\) in the same scale as the witness construction so that the full marked system is soluble over the reals in the physical region and over every \(\mathbb Z_p\) with primitive radii.** There is a small explicit mod-five gate; no other finite congruence obstruction remains for these \(h\). The missing step is simultaneous integral solvability in the physical box. Neither the local result nor the averaged representation count proves that.

## The fixed-target equations

Use \(N=5T(m)+mD/2\), \(T(n)=(n^3-n)/6\) and the bank congruences \(m\equiv m_0=1704860323\bmod24K,\ D\equiv220\bmod L\), with \(K=49\cdot121\cdot19\cdot23\cdot47\), \(L=192K\). Write
\[
P=40a^2+25aq+5q^2,\quad Q_0=20a^2+8aq+q^2,\quad
u=q+5a,\quad \lambda=5-3(D+h),\quad R=3hm.
\]
The off-resonance height equation \(h(m+a)=(q^3-q)/3+a(P-D)\) becomes the plane cubic
\[
u^3-u-5a^3+\lambda a=R. \tag{1}
\]
The rest of the system is
\[
x^2+z^2=S(a,q),\qquad
2S(a,q)=D+qm-aq+h-Q_0. \tag{2}
\]
At an integer point with the original positivity and distinctness inequalities, the five actual arguments are \(m+a\pm x,\ m+a\pm z,\ m-4a-q\). The moment identity in the off-resonance chart proves that their tetrahedral sum is exactly \(N\). No divisibility proxy is being substituted for (1)–(2).

The projectivization of (1) is smooth in characteristic zero. At infinity the leading binary cubic has three distinct roots over the algebraic closure. In the affine chart a singular point would have \(3u^2=1,\ 15a^2=\lambda\). Here \(\lambda<0\), so \(u\) is real, \(a\) is nonzero purely imaginary, and the critical value \(-5a^3+\lambda a=(2/3)\lambda a\) is nonzero purely imaginary. It cannot sum with \(u^3-u\) to the real \(R\). A smooth plane cubic has genus one. Its three points at infinity are not rational over \(\mathbb Q\), since their slope satisfies \(u^3=5a^3\). Thus the projection of the fixed-target problem is a genuine genus-one curve and not a rational parametrization obtained from an infinite point.

For \(p\ge7\) an explicit bad-reduction indicator is
\[
\mathfrak D=(135R^2+20-4\lambda^3)^2-10800R^2.
\]
Its vanishing mod \(p\) is equivalent to a geometric affine singularity: the two critical summands are \(\pm A,\pm B\) with \(A^2=4/27,\ B^2=4\lambda^3/135\). Their four summed values give the expression after clearing denominators. This diagnostic does not need to be nonzero for the following local solvability.

## Integral local solutions with a primitive norm

Fix \(h\equiv1\bmod6L\) and \(h\not\equiv0\bmod5\). It suffices to also take \(D+h\not\equiv0\bmod5\). This excludes at most one of the four unit classes mod 5. More precisely, in the excluded class a local solution exists at 5 exactly when \(3hm\equiv0,\pm1\bmod5\).

For \(p\ge7\), the projective cubic has distinct smooth points at infinity geometrically. A geometric line component would have \(u=ra+s\): a vertical line is impossible, and comparison of the cubic, quadratic, linear and constant coefficients gives \(r^3=5,\ s=0,\ r=\lambda,\ R=0\). Conversely in that case the cubic factors as
\[
(u-\lambda a)(u^2+\lambda au+\lambda^2a^2-1).
\]
The origin is then an affine smooth point of (1). Moreover \(S(0,0)=(D+h)/2\) is a unit: otherwise \(\lambda=5\), incompatible with \(\lambda^3=5\bmod p\) at \(p\ge7\).

In the remaining cases (1) is geometrically irreducible, since a reducible plane cubic would have a line component. At any split prime \(p\equiv1\bmod4\) with \(p\ge13\), there is a nonsingular affine point: for a smooth cubic use the [Hasse bound](https://download.uni-mainz.de/mathematik/Algebraische%20Geometrie/Lehre/WS23.Padische.Hasse.III.pdf) and remove at most three points at infinity. For an irreducible singular cubic, the normalization has genus zero and \(p+1\) points; removing at most two above its singular point and at most three at infinity leaves a point. Over a split field every norm value, including zero, has a primitive two-square solution (factor the norm into two linear factors). This solution is nonsingular and lifts.

For inert primes \(p\equiv3\bmod4,\ p\ge19\), we need the extra mark \(S\ne0\bmod p\). The quadratic \(2S(a,u-5a)=0\) cannot contain a component of the irreducible cubic, and removes at most six points by Bézout. At smooth reduction \(p+1-2\sqrt p>9\) for \(p\ge19\), more than the six excluded norm-zero points and the three at infinity. At singular reduction the genus-zero lower bound \(p+1-2-3>6\) also suffices. Thus an affine nonsingular unit-norm point exists. Over \(\mathbb F_{p^2}\) the norm onto \(\mathbb F_p^\times\) is surjective, so the two-square equation has a primitive nonsingular point. In all these odd-prime cases lift first the cubic point by a unit partial derivative and then the norm by one of its unit partial derivatives.

At 5, equation (1) reduces to \(u^3-u+\lambda a=R\). If \(D+h\ne0\bmod5\), its coefficient of \(a\) is a unit. Otherwise the image of \(u^3-u\bmod5\) is exactly \(\{0,\pm1\}\); the derivative in \(u\) is a unit everywhere mod 5. Since 5 splits, no further norm gate occurs.

At the remaining primes \(2,3,7,11\) use the fixed rows of the earlier bank, \( (a,q)\equiv(5,3)\bmod8,\ (0,7)\bmod9,\ (0,5)\bmod49,\ (1,79)\bmod121\), respectively. Substituting \(h=1,D=220,m=m_0\) gives the cubic congruence at those precisions and a unit derivative in \(q\); the stated bank congruences preserve these tests (at 3 the factor of 3 multiplying \(m,D,h\) gives the needed mod-9 precision). Hensel lifting in \(q\) preserves the chosen norm residues. In each odd case \(S\) is a unit. At 2 one has \(S\equiv1\bmod4\); subtract 0 or 4 to obtain an odd square class mod 8, giving one odd radius and one even radius. Thus the stipulated primitive local solution exists everywhere.

## The real region and the pointwise gap

For any fixed \(0<\delta<1/42\), choose \(h\asymp1.05Y^{3\delta}\) prime in one of the locally admissible fixed classes. Classical primes in fixed arithmetic progressions suffice; the choice at 5 comes from a fixed finite list. Taking real \(a\asymp0.10Y^{1/3+\delta}\), the positive \(q\) root of the height equation stays comparable to \(Y^{1/3+\delta}\), uniformly for \(Y\le m\le2Y\) and the bank's \(D\) window. The cubic is increasing there; already \(q=0\) and \(q=2Y^{1/3+\delta}\) bracket the target for the stated constants at large \(Y\). Then \(S\asymp Y^{4/3+\delta}\). Pick distinct positive real radii of that norm, both much larger than \(a+q\) and much smaller than \(m\). This realizes the original real positivity and distinctness constraints.

Thus a fixed target and a fixed prime shift pass every local test simultaneously in the ordinary sense of local solvability. In particular fixed-prime tests cannot identify the remaining exceptions of this chart. The unsolved obligation is to find actual integral points on (1)–(2) in the specified archimedean box for each target, or to bridge from this chart to a family that does. A local point is not a global rational point, and a rational point is not an integral point in the box.

## Archive draws and exact replay

- [March elliptic and class-field experiment](https://github.com/eliottcassidy2000/math/commit/7e176816e361f229917ecc265ced2e3a3d7a3e8f) prompted using critical values to identify bad reductions rather than treating every prime through one generic count. The quartic indicator here is for this plane cubic, not an imported elliptic discriminant.
- [August confluent Hasse observer](https://github.com/eliottcassidy2000/math/commit/8840a72c6631b1f40d99fd11b8ce01bfd575d5fe) suggested keeping a nonzero derivative alongside each finite read. Here that mark is what permits lifting the cubic and then the norm separately.
- [October integral choice-network audit](https://github.com/eliottcassidy2000/math/commit/78ab39ac9a58a17c327cdbdb041fea0ded571d1a) distinguished local or rational quotient information from a usable integral lift. This chart illustrates the same logical distinction but uses no network theorem.

The replay exhausts 159,948 small-field parameter triples for its named primes, verifies the exact 5-gate and the fixed CRT rows, and checks the discriminant on every rational affine singularity it encounters. It does not replace the local proof for larger primes.

```js
const mod=(a,p)=>(a%p+p)%p;
const f=u=>u*u*u-u;
let tests=0,good=0,bad5=0,normTests=0,singular=0;
for(const p of [5,13,17,19,23,29,31,43]){
 const roots=Array.from({length:p},()=>[]),squares=new Set(Array.from({length:p},(_,i)=>mod(i*i,p)));
 const split=squares.has(p-1);
 for(let u=0;u<p;u++)roots[mod(f(u),p)].push(u);
 for(let m=0;m<p;m++)for(let D=0;D<p;D++)for(let h=0;h<p;h++){
  const L=mod(5-3*(D+h),p),R=mod(3*h*m,p);
  const disc=mod((135*R*R+20-4*L*L*L)**2-4*135*R*R*20,p);
  let pass=false;
  for(let a=0;a<p;a++)for(const u of roots[mod(R+5*a*a*a-L*a,p)]){
   const F1=mod(3*u*u-1,p),F2=mod(L-15*a*a,p);
   if(!F1&&!F2){singular++;if(p>=7&&disc!==0)throw Error("critical discriminant");continue;}
   const q=mod(u-5*a,p), S2=mod(D+q*m-a*q+h-20*a*a-8*a*q-q*q,p);
   if(split||S2)pass=true;
  }
  const exp=p!==5||mod(D+h,p)!==0||[0,1,4].includes(R);
  if(pass!==exp)throw Error("local criterion "+[p,m,D,h]);
  tests++;if(pass)good++;else bad5++;
 }
}
const K=49*121*19*23*47,m0=1704860323;
for(const [p,power,a,q] of [[2,8,5,3],[3,9,0,7],[7,49,0,5],[11,121,1,79],[19,19,0,6],[23,23,0,4],[47,47,0,38]]){
 const D=220,h=1, m=mod(m0,power), u=q+5*a,L=5-3*(D+h);
 if(mod(f(u)-5*a*a*a+L*a-3*h*m,power)!==0||mod(3*u*u-1,p)===0)throw Error("bank row");
 const S2=D+q*m-a*q+h-20*a*a-8*a*q-q*q;
 if(!(p===2?mod(S2,8)===2:mod(S2,p)!==0))throw Error("bank norm");
 normTests++;
}
console.log({tests,good,bad5,normTests,singular});
```
