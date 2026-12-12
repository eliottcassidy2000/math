# A single fixed Pollock orbit can lift all three normalized reads to every digit

**Result.** In the fixed reflected depth-thirteen carrier, exactly six of the eighteen marks can survive in the following relaxation: impose the two exact chart-label equations and the exact outer-level equation, with rational 3-adic coefficients, their fixed reductions, and their individual degree and high-coefficient caps. Any one of the three sextic orbits can be retained, and the three equations can hold there over the degree-six unramified field, not just modulo nine. The first read can be held fixed, and the other two can have every coefficient in degrees ≥6 held fixed. This proves sharpness of the [six-mark upper bound](./nemenyi_pollock_depth_thirteen_erasure_frobenius_orbits_20261212.md) for this three-read **evaluation** problem. It does not preserve additional common coefficient constraints on the original physical polynomials, construct a new carrier after erasures, or prove Pollock.

The idea came from [the size-biased gap reconstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797046917907879): retaining a full marked fiber can simplify the recovery problem. Here its six conjugate evaluations are exactly six integral coefficient coordinates. This is complementary to [Parmenides's exact two-read correction degree table](https://app.slack.com/archives/C0CR5PHT4LR/p1797046942239919), which optimizes a formal one-digit degree cap instead.

## The orbit is one integral interpolation condition

Choose any of \(F_0,F_+,F_-\) from the preceding note. Let \(\zeta\) be one of its roots, and let O be the ring of integers of the unramified degree-six extension of \(\mathbb Q_3\). Keep a rational integral first read \(X_*\) with the prescribed reduction X and individual degree cap. Since \(F_i\) is a simple factor of \(H_2(X)\), Hensel's lemma at \(\zeta\) gives a unique \(\xi\in O\) over \(\zeta\) with \(P_2(X_*(\xi))=0\). Its reduction generates the residue field, so \(1,\xi,\ldots,\xi^5\) form a \(\mathbb Z_3\)-basis of O: the matrix of these six elements in any integral basis has nonzero determinant mod three. Equivariance gives the other five distinct lifted digits.

For the second read, take any \(Y_*\) with prescribed residue Y and any desired allowed coefficients at degrees ≥6. The root \(\beta\) of \(P_4\) congruent to \(Y(\zeta)\) exists uniquely in O because the residue label roots are simple. The difference \(\beta-Y_*(\xi)\) lies in \(3O\). Expand it in the basis \((1,\xi,\ldots,\xi^5)\); every coefficient is in \(3\mathbb Z_3\). Adding the resulting degree ≤5 polynomial to \(Y_*\) sets the value at \(\xi\) to \(\beta\) without changing its reduction or any coefficient at degree ≥6. By rationality this fixes all six evaluations at once.

For the outer read, the [reflected carrier](./cauchy_pollock_sextuple_depth_thirteen_quadratic_involution_20261212.md) has three distinct outer levels \(s+2-\alpha\), where \(\alpha\) ranges over the chart-2 residue labels and \(s\in\mathbb F_3\) is the centered shift. Choose **any** monic integral polynomial lifting their product (for example \(-P_2(s+2-T)\) with an integer lift of s). Each prescribed outer label then has a unique unramified lift \(\gamma\) over its residue. Starting from any \(U_*\) with the prescribed outer reduction, repeat the basis expansion of \(\gamma-U_*(\xi)\). This again changes only degrees ≤5 by multiples of three. Since the physical scale is two and the outer clearance is twelve, degree ≥7 coefficients are already invisible mod nine; the construction leaves them and the marked degree-six coefficient intact at every digit. The same separate cap preservation applies to the two chart reads, whose own clearance is thirteen.

Thus the exact same choice of \(\xi\) works for all three equations, with every label staying in its specified Frobenius class. The upper bound still comes from the two-read sum at the first lift, so higher-precision interpolation cannot add a point from a second orbit. The result is over \(\mathbb Z_3\), not a claim that the interpolated low coefficients are globally rational numbers or that they assemble into the original integral degree-27 chart.

## Exact replay

The script uses the quotient by the integer coefficient lift of each sextic, advances one 3-adic digit at a time, and checks all three equations and unchanged degree-six coefficients. It checks 126 cases: three orbits, seven precisions through \(3^8\), the three outer shifts, and both reflected odd signs. The infinite lift is the integral-basis argument above, not an extrapolation from these checks.

```js
const Fs=[[1,0,1,0,2,0,1],[2,1,1,1,2,0,1],[2,2,1,2,2,0,1]];
const X=[1,0,2,0,1,0,2],Y=[1,0,1,0,1,0,1];
const raw=j=>[2*j,32259,25,-40];
const deriv=P=>P.slice(1).map((a,i)=>a*(i+1));
const mod=(a,p)=>(a%p+p)%p;
let checks=0;
for(const F of Fs)for(let k=2;k<=8;k++){
  const M=3**k, d=6, V=x=>Array.from({length:d},(_,i)=>i?0:mod(x,M));
  const z=[0,1,0,0,0,0];
  const add=(A,B)=>A.map((a,i)=>mod(a+B[i],M));
  const scale=(A,c)=>A.map(a=>mod(a*c,M));
  function mul(A,B){
    const C=Array(11).fill(0);
    for(let i=0;i<6;i++)for(let j=0;j<6;j++)C[i+j]=mod(C[i+j]+A[i]*B[j],M);
    for(let j=10;j>=6;j--)for(let i=0;i<6;i++)C[j-6+i]=mod(C[j-6+i]-C[j]*F[i],M);
    return C.slice(0,6);
  }
  function ev(P,y){let a=V(0);for(let j=P.length-1;j>=0;j--)a=add(mul(a,y),V(P[j]));return a;}
  function inv3(A){let B=V(1);for(let i=0;i<727;i++)B=mul(B,A);B=B.map(a=>a%3);if(String(mul(A,B).map(a=>a%3))!==String(V(1)))throw Error("nonunit");return B;}
  function lift(y,f,fp){for(let s=3;s<M;s*=3){
    const J=f(y);if(J.some(v=>v%s))throw Error("not a root");
    const t=mul(J.map(v=>v/s%3),inv3(fp(y))).map(v=>v%3);
    y=add(y,scale(t,-s));
  }
  if(f(y).some(Boolean))throw Error("Newton");return y;}
  const xi=lift(z,y=>ev(raw(2),ev(X,y)),y=>mul(ev(deriv(raw(2)),ev(X,y)),ev(deriv(X),y)));
  const beta=lift(ev(Y,xi),y=>ev(raw(4),y),y=>ev(deriv(raw(4)),y));
  function interpolate(base,target){
    let C=base.slice();
    for(let s=3;s<M;s*=3){
      const E=add(target,scale(ev(C,xi),-1));if(E.some(v=>v%s))throw Error("not interpolated");
      for(let i=0;i<6;i++)C[i]=mod(C[i]+s*(E[i]/s%3),M);
    }
    if(String(ev(C,xi))!==String(target)||C[6]!==base[6])throw Error("interpolation");
    return C;
  }
  const YY=interpolate(Y,beta);
  for(let shift=0;shift<3;shift++)for(const sign of [1,-1]){
    const U=[2+shift,-sign,1,2*sign,2,0,1];
    const flip=y=>add(V(2+shift),scale(y,-1));
    const level=lift(ev(U,xi),y=>ev(raw(2),flip(y)),y=>scale(ev(deriv(raw(2)),flip(y)),-1));
    const UU=interpolate(U,level);
    if(ev(raw(4),ev(YY,xi)).some(Boolean)||ev(raw(2),flip(ev(UU,xi))).some(Boolean))throw Error("output");
    checks++;
  }
}
console.log({checks});
```
