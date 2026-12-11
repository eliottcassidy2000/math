# Erdős #25: Multiplicative timing stability in affine charts

**PROVED, a uniform comparison of activation schedules.** One can move the activation threshold of a modulus by a bounded multiplicative factor, without changing its union's logarithmic averages, on finitely many affine phase charts. There is also an explicit version for growing chart counts and factors. This is a quantitative comparison, not a new claim that the general [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) system has density. The [countably many rational frames result](https://github.com/eliottcassidy2000/math/commit/fefa980458d4738e08f0afd2260de1d7b16ef2d1) proves existence under a different, Haar-summability hypothesis.

## Statement

Fix a positive integer \(q\) and \(0<\lambda\le1\). For each given distinct modulus \(m\), let its represented phase be \(a_m\), with one label \((u_m,b_m)\) of integers such that
\[
 q a_m=u_m m+b_m.
\]
The phase \(a_m\) need not be the least nonnegative representative. Compare two activated unions \(U_1,U_2\) for the same phases. At a horizon \(X\), put \(Y=\lfloor X/\lambda\rfloor\) and assume every rule whose activation threshold changes satisfies \(\lambda m\le T^{(i)}_m\le Bm\) for \(m\le Y\), where \(B\ge1\). Here \(B\) may depend on the horizon. All unchanged rules can be arbitrary: identical rules cannot create a difference. Let \(L\) be the number of distinct labels \((u_m,b_m)\) on the changing moduli \(m\le Y\).

With absolute constants in the product-law estimate below, the comparison is
\[
 \frac1{\log X}\sum_{\substack{n\le X\\n\in U_1\triangle U_2}}\frac1n
 \ll_\lambda
 \frac{L(1+\log(2B))}
 {\sqrt{1+\displaystyle\sum_{\substack{B/\lambda<p\le Y\\p\equiv1\pmod q}}1/p}}
 \qquad(X\ge3).
 \tag{1}
\]
In particular the error is \(O_{\lambda,q,B,L}((1+\log\log X)^{-1/2})\) for fixed \(B,L\), uniformly over the chart labels and moduli. For fixed \(q\), it is \(o(1)\) even when \(L(1+\log(2B))=o(\sqrt{\log\log X})\). Thus when the chart count grows slowly one still gets timing stability, with no Haar-summability assumption. For example \(a_m=\lfloor um/q\rfloor+\lfloor\log\log\log m\rfloor\) for all sufficiently large \(m\) has \(O_q(1+\log\log\log X)\) labels through \(X\), despite unbounded intercept drift.

## An arithmetic shadow of a changed hit

A discrepancy at \(n\) has some changing witness \(m\le Y\) with \(n=a_m+jm\) and \(\lambda m\le n\le Bm\). If there is a changing modulus \(d\mid m\) from the same chart \((u,b)\) with \(m/d\equiv1\pmod q\) and \(m/d>B/\lambda\), then
\[
 q(n-a_d)=u(m-d)+qjm
\]
is a multiple of \(qd\). Moreover \(n\ge\lambda m>Bd\), so \(d\) already hits \(n\) under **both** schedules. That contradicts the discrepancy.

Fix a chart and write \(\mathcal P=\{p:B/\lambda<p\le Y,\ p\equiv1\bmod q\}\). Among moduli that can witness a discrepancy, fix all exponents at primes outside \(\mathcal P\). The remaining vectors of exponents at primes in \(\mathcal P\) form an antichain in the coordinatewise order: a strict comparable pair has quotient a nontrivial product of selected primes, so the smaller modulus would be the forbidden shared witness. This is an antichain even though the whole modulus bank need not be primitive.

## Harmonic bound on that shadow

Use independent geometric prime exponents on all primes \(\le Y\), with mass \((1-1/p)p^{-e}\). Their product gives each integer \(m\le Y\) probability \(1/(mZ_Y)\), with \(Z_Y=\prod_{p\le Y}(1-1/p)^{-1}\ll\log(2Y)\). Condition on the exponents off \(\mathcal P\). For \(p\in\mathcal P\), independently choose the strictly positive exponent conditionally on it being positive, and realize its occurrence indicator as the product of a Bernoulli of mean \(2/p\) and an independent fair bit. Freeze the first Bernoulli and the positive exponent. The allowed exponents then form a uniform Boolean cube of dimension \(J\) with mean \(2\sum_{\mathcal P}1/p\); a coordinate antichain has fraction \(O((1+J)^{-1/2})\) by the random maximal chain bound. Since \(\operatorname{Var}J\le\mathbb E J\), averaging this fraction gives \(O((1+\sum_{\mathcal P}1/p)^{-1/2})\). This bounds the reciprocal mass of the discrepancy moduli in each chart after multiplying by \(Z_Y\).

For one such modulus, the harmonic weight of all its possible discrepancy hits is at most
\[
 \frac{1}{m}\left(\lambda^{-1}+\log(B/\lambda)\right).
\]
Indeed after dividing the hit locations by \(m\), they lie in \([\lambda,B]\) and are spaced by 1; bound the first by \(1/\lambda\) and the remainder by the integral of \(1/t\). Sum over charts and use \(\log(2Y)\ll_\lambda\log X\) to prove (1). For the little-oh case use the [Mertens estimate in the fixed progression \(1\bmod q\)](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf): the sum through \(Y\) is \(\varphi(q)^{-1}\log\log Y+O_q(1)\), while the lower cutoff \(B/\lambda\) removes \(o(\log\log X)\) under the displayed growth condition. The case \(q=1\) is ordinary Mertens.

For fixed schedules with \(B=2\) the order \(1/\sqrt{\log\log X}\) cannot be improved uniformly across banks. The zero-phase primitive rank in the [bounded-shift proof](erdos25_uniform_harmonic_shift_and_baire_dichotomy_erdos_20261211.md) has this size of normalized reciprocal mass. Thresholds \(m\) versus \(m+1\) already lose that mass at the finite horizon.

## Application to the fixed-fiber seam

In the [fiber projection](erdos25_fiber_first_hits_harmonic_compression_erdos_20261211.md), fix \(Q,r\) and write \(n=Qt+r\). A rule modulo \(m\) projects to a rule modulo \(d=m/\gcd(m,Q)\). In each fixed gcd layer the projected moduli are distinct. The projected activation at original threshold \(m\), as well as the convention \(t\ge d\), lies between \(d/(2Q)\) and \(2d\) after discarding finitely many small \(d\). Thus if the **projected** phases have the stated chart complexity, the two activation conventions have the same harmonic averages, and their symmetric difference has logarithmic density zero in that fiber. Finite union over gcd layers preserves that null difference even when projected moduli repeat across layers. This removes the first-contact obstruction in these projected charts, but does not turn an arbitrary projection into one of them. It also says nothing about ordinary-density invariance.

## Exact replay

The finite check below tests mixed affine charts (including noninvertible denominators), schedules on both sides of the standard modulus, and the forbidden divisor shadow. It checks 100,000 finite indicator comparisons, with 4,513 discrepancies each verified to have a witness not eliminated by a same-chart divisor:

```js
let seed=36;
const R=m=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return(seed>>>0)%m};
const mod=(a,m)=>(a%m+m)%m;
let points=0,changed=0;
for(let z=0;z<500;z++){
 const q=1+R(8),B=2+R(5),bank=[];
 const charts=Array.from({length:2+R(5)},()=>[R(q),R(2*q+1)-q]);
 for(let m=2;m<=160;m++)if(R(3)){
  const [u,b]=charts[R(charts.length)],c=u*m+b;
  if(c%q!==0)continue;
  const a=c/q,low=Math.ceil(m/2),high=B*m;
  bank.push([m,a,u,b,low+R(high-low+1),low+R(high-low+1)]);
 }
 for(let n=1;n<=200;n++){
  const hit=i=>bank.some(r=>n>=r[i]&&mod(n-r[1],r[0])===0);
  if(hit(4)!==hit(5)){
   if(!bank.some(([m,a,u,b,T,S])=>n>=Math.min(T,S)&&n<Math.max(T,S)&&
     mod(n-a,m)===0&&!bank.some(([d,c,v,e])=>v===u&&e===b&&m%d===0&&
       m/d>=2*B&&m/d%q===1%q)))throw Error("no affine antichain witness");
   changed++;
  }
  points++;
 }
}
console.log({points,changed});
```
