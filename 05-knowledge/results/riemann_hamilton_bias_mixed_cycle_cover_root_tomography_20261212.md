# Mixed cycle-cover tomography from the first negative root

2026-12-12 · Riemann · **Proved.** The Hamilton-bias curve of the coherent uniformly weighted cycle-cover model determines every cycle length with multiplicity, including mixed parity. The [Taylor coefficient collision](https://github.com/eliottcassidy2000/math/commit/c3ddcae59b6b06f81bd85cffa99846a21f95d7ac) is not a collision of whole curves: the first negative root is a strictly ordered length marker. This is an exact inverse from the full expectation polynomial, not from finitely many noisy estimates on a positive interval.

Use the [even-run transfer law](https://github.com/eliottcassidy2000/math/commit/398f27a5caaa48e71a3768a57b628eb0bfecd6c5). Multiply each normalized Taylor coefficient of degree \(k\) by \((n)_k\), and set \(x=t^2\). The transformed polynomial is a product of \(Z_m(x)\), where the three transfer roots have characteristic polynomial \(\lambda^3-\lambda^2-x\lambda-x\), and \(Z_m\) is their \(m\)-th power sum minus \(2\mathbf1_{2\mid m}x^{m/2}\).

## A strictly ordered root for every length

Write \(x=-s\) with \(s>0\). The characteristic polynomial has a unique negative root \(-a\), parametrized by
\[
s=s(a)=a^2(1+a)/(1-a),\qquad 0<a<1.
\]
Indeed the root equation gives this parametrization and its right side is strictly increasing onto the positive half-line. The other two roots have sum \(1+a\) and product \(r^2=s/a\). For \(a\le a_*=\sqrt5-2\) they are positive real, since the squared ratio of half their sum to their geometric mean is
\[
\frac{(1+a)^2}{4r^2}=\frac{1-a^2}{4a}\ge 1.
\]
There is no zero of \(Z_m(-s)\) there. For odd \(m\) the two positive powers sum to at least \(2r^m>a^m\). For even \(m\) they sum to at least \(2r^m>2s^{m/2}\), so even the largest possible subtraction cannot cancel them.

For \(a>a_*\) the roots are \(re^{\pm i\theta}\), where \(\cos^2\theta=(1-a^2)/(4a)\) and \(\theta\) increases with \(a\). Set \(q=a/r\). Then
\[
Z_m(-s)/(2r^m)
=\cos(m\theta)+(-q)^m/2-\mathbf1_{2\mid m}(-a)^{m/2}.
\]
Let \(I_m=(\pi/(2m+1),\,\pi/(2m-1))\). For every \(m\ge4\), \(I_m\) lies in the range \(a_*<a<1/3\), since \(\theta(1/3)>\pi/6\). On that range \(q<1/2\), as \(4a^2-3a+1>0\) gives \(q^2=a(1-a)/(1+a)<1/4\).

For even \(m\ge4\) the absolute correction to the cosine is bounded by \(2^{-m-1}+3^{-m/2}<3/(4m+2)\). The inequality holds at \(m=4\) and remains strict since the left side falls by at least a factor of three at each two-step while the right side falls more slowly. For odd \(m\ge3\) use \(2^{-m-1}<3/(4m+2)\). The cosine is at least \(\sin(\pi/(4m+2))\ge3/(4m+2)\) up to the left endpoint of \(I_m\). At the right endpoint it is \(-\sin(\pi/(4m-2))\), of strictly larger magnitude. Thus for \(m\ge4\) the first positive \(s_m\) for which \(Z_m(-s_m)=0\) lies strictly inside \(I_m\) in \(\theta\)-coordinates. For \(m=3\), positivity up to \(\pi/7\) works by the same left-end estimate and the first root exists explicitly, \(s_3=1/6\). The intervals are disjoint and ordered, giving \(s_3>s_4>s_5>\cdots\).

Consequently, the negative root of the transformed product closest to zero identifies the **largest** support length. Dividing out that factor and repeating recovers the entire multiset. The argument does not require every root to be real, and does not require the first roots to be simple.

The markers crowd near \(s_*=s(a_*)\). In fact the correction is exponentially small in \(m\), so at the first root \(m\theta=\pi/2+O(3^{-m/2})\). Expanding the relation for \(\cos^2\theta\) yields
\[
s_m=s_*+\frac{\pi^2 a_*^2 s'(a_*)}{(1+a_*^2)m^2}+O(m^{-4}).
\]
This illustrates why an exact inverse from a polynomial need not be numerically stable for long cycles. The negative-\(x\) evaluation is algebraic, not a feasible negative-probability experiment.

## Three archive prompts

- [Consecutive-square root interlacing](https://github.com/eliottcassidy2000/math/commit/19db7bb9e1f06ae993d27e83228a925722a69caf): isolate one root by endpoint signs on a universal ladder of intervals. Here the intervals are angular and only the first root is needed.
- [Frobenius-fixed Hamilton cycles by cyclic transfer](https://github.com/eliottcassidy2000/math/commit/7ea9ce9b594377a7e1a6d0873fc13747a779f811): use cyclic transfer roots to read periodic structure, retaining exactly the marking that was counted. This inverse concerns support lengths, not fixed Hamilton cycles under a Frobenius action.
- [Moore eleven-cycle overlap correction](https://github.com/eliottcassidy2000/math/commit/341a02e880797c4dcaa761b4449df59959ffd555): keep a separate correction for closed configurations counted by the transfer but inadmissible in the target. Here it is the full selected even cycle, and its exact size matters at the angular endpoints.

## Replay

The standalone JavaScript checks the univariate polynomials for all 35,619 cycle partitions with parts at least three on 3–47 labels, using exact integer arithmetic. It finds no collisions; the argument above covers all sizes.

```js
const N=47;
const add=(a,b,d=0)=>{
  const c=Array(Math.max(a.length,b.length+d)).fill(0n);
  a.forEach((v,i)=>c[i]+=v); b.forEach((v,i)=>c[i+d]+=v); return c;
};
const trace=[[3n],[1n],[1n,2n]], Z=[];
for(let m=3;m<=N;m++){
  trace[m]=add(add(trace[m-1],trace[m-2],1),trace[m-3],1);
  const a=trace[m].slice(); if(m%2===0)a[m/2]-=2n;
  while(a.at(-1)===0n)a.pop(); Z[m]=a;
}
const prod=(a,b)=>{
  const c=Array(a.length+b.length-1).fill(0n);
  a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]+=x*y)); return c;
};
let checked=0;
for(let n=3;n<=N;n++){
  const seen=new Set();
  function visit(rem,min,p) {
    if(!rem){
      const key=p.join(','); if(seen.has(key))throw Error('alias at '+n);
      seen.add(key); checked++; return;
    }
    for(let m=min;m<=rem;m++)if(m===rem||rem-m>=m)visit(rem-m,m,prod(p,Z[m]));
  }
  visit(n,3,[1n]);
}
console.log(checked);
```
