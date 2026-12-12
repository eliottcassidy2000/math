# Sharp root recovery from a noisy empty-mark spectrum

**Dec 12, 2026.** [Shannon's empty-mark inverse](https://github.com/eliottcassidy2000/math/commit/8a69663a414f60e509c9045233a3fe9d36c14078) recovers the missing constant of a shared-CRT occupancy polynomial from the exact old spectrum and one padded eigenvalue. Recovering the **individual occupancies** is less well conditioned. For \(D\ge3\), the sharp uniform exponent on exact old spectral fibers is \(1/(D-1)\), not \(1/D\) and not the \(1/2\) exponent seen on any one fixed nontrivial fiber. For \(D=2\) the sharp exponent is \(1/2\).

Precisely, let \(p,\tilde p\) be probability vectors on \(D\) marks with the same old spectrum, and let \(\lambda,\tilde\lambda\) be the largest divided eigenvalues after appending \(m\ge1\) empty marks. With the coordinates sorted increasingly,
\[
  \max_i|p_i-\tilde p_i|
      \le C_D|\lambda-\tilde\lambda|^{1/(D-1)}
       \qquad(D\ge3).
\]
The constant can be taken independent of the padding \(m\), including coherently refined CRT charts. The sharpness assertion is for real occupancies; at \(D=2,3\) it also has rational examples. At larger \(D\) we do not assert rational sharpness or existence of ideal rational aliases in every dimension.

## Uniform upper estimate

The old spectrum determines the derivative \(Q'\) of \(Q(x)=\prod_i(x-p_i)\), and hence all its critical points. Set \(S=(\sum_i(p_i-\mu)^2)^{1/2}\) for \(\mu=1/D\). For \(D\ge3\) this is the same for both profiles (the second elementary coefficient is known). If \(S=0\) the fiber is a singleton. Otherwise the derivative's roots \(c_j\), after centering at \(\mu\), satisfy
\[
 \sum_{j=1}^{D-1}(c_j-\mu)^2=\frac{D-2}{D}S^2.
\]
This is just the second coefficient of the differentiated centered polynomial. In particular at every real point there is some critical point at distance \(\gg_D S\), by the span of the centered critical points.

For each coordinate \(i\), \(p_i,\tilde p_i\) lie in the same closed critical interval, by interlacing. Let \(L=|p_i-\tilde p_i|\). Throughout the middle half of that interval segment of length \(L\), all critical points lie at distance at least \(L/4\), and one at distance \(\gg_D S\). The sign of \(Q'\) cannot change inside the segment. Thus for the hidden constant difference \(\Delta C\),
\[
   |\Delta C|=\left|\int_{p_i}^{\tilde p_i}Q'(t)\,dt\right|
     \gg_D S L^{D-1}.
\]
The equality follows by evaluating the common nonconstant part of the polynomial at the two roots. Endpoint critical points, including repeated ones, pose no problem.

On the other hand, the padded characteristic polynomial is \((mQ+xQ')/(D+m)\). Write \(Q=F+C\), with \(F(0)=0\); then \(C=-F(\lambda)-\lambda F'(\lambda)/m\). Rank-one interlacing puts both largest padded eigenvalues in \([\mu-S,\mu+S]\). On that interval the derivative of the right-hand side, as a function of \(\lambda\), is bounded by \(C_D S^{D-2}(S+1/m)\), since \(F'=Q'=D\prod_j(x-c_j)\), and the argument is an eigenvalue between zero and one. Consequently
\[
    L^{D-1}\le C_D S^{D-3}(S+1/m)|\lambda-\tilde\lambda|.
\]
Since \(S\le1\), this proves the uniform bound and gives an extra clustered-spectrum prefactor when \(D>3\). On any fixed nonsingleton fiber the critical points have a strictly positive minimum spacing (a repeated critical point forces one constant). In the same integral argument, all but at most one critical factor are then uniformly separated for short segments. This gives the stronger fiber-dependent square-root bound, and away from critical roots local Lipschitz control. For \(D=2\), use \(Q=x^2-x+C\), the ordinary quadratic root formula, and the padded hidden-coefficient Lipschitz bound directly.

With a noisy largest eigenvalue and an exact old spectrum, project its value to the feasible eigenvalue range before inverting. The resulting pairwise estimate yields the above error exponent in the scalar noise. This does not treat joint errors in the old spectrum.

## Sharpness via one separated root

Let \(s=D-1\ge2\). Choose fixed \(0<a<b\) with \(s a+b=1\), and a monic degree-\(s\) polynomial \(q\) with simple real roots of sum zero. Compare
\[
 Q_\delta(x)=(x-b)\delta^s q((x-a)/\delta),\qquad
 \widetilde Q_\delta(x)=Q_\delta(x)+t\delta^s
\]
for a sufficiently small nonzero fixed \(t\). These have the same derivative and root sum. On the \(x=a+\delta y\) scale the second polynomial tends after division by \(\delta^s\) to \((a-b)q(y)+t\). Since the roots at \(t=0\) are simple, a small \(t\) leaves \(s\) distinct real roots near them, with a nonzero displacement for each fixed scaled root. The remaining real root tends to \(b\). For all small \(\delta\), both polynomials therefore have positive occupancy roots and the sorted root discrepancy is \(\asymp\delta\).

At \(\delta=0\), the largest padded eigenvalue is the simple root strictly between \(a\) and \(b\): in the secular equation \(1+\sum p_i/( (D+m)(x-p_i))=0\) the value decreases from \(+\infty\) to \(-\infty\) across that gap. Thus the derivative of \(mQ+xQ'\) at that root is nonzero. The two padded polynomials differ by \(m t\delta^s\), so their largest eigenvalues differ by \(\asymp\delta^s\) for every fixed \(m\). This rules out any improvement to the uniform exponent. At \(D=2\), perturb \((1/2,1/2)\) to \((1/2-\delta,1/2+\delta)\); the constant changes by \(-\delta^2\) and the largest padded eigenvalue has a nonzero derivative with respect to it. At \(D=3\) a rational sharp family can instead use rational points on the circle of fixed sum and fixed squared sum through the rational double-root profile \((a,a,b)\). The circle is rationally parametrized from that point, and its tangent there separates the equal roots linearly; evaluating the constant change at \(x=a\) gives a quadratic difference. This realizes the same fold with rational occupancies.

## Numerical illustration

The script checks the scaling family for twelve small configurations. It is a floating-point illustration; the bound and optimality above follow from the derivative, integral, and interlacing proofs.

```js
function zero(f,a,b){
 let u=f(a);if(u*f(b)>0)throw Error("sign");for(let i=0;i<75;i++){
  const c=(a+b)/2;if(c===a||c===b)return c;const v=f(c);
  if(!v)return c;if(u*v>0){a=c;u=v;}else b=c;
 }return (a+b)/2;
}
const out=[];
for(let D=3;D<=6;D++)for(const delta of [1/32,1/64,1/128]){
 const m=D-1,a=1/(2*D),b=1-m*a;
 const p=Array.from({length:m},(_,i)=>a+delta*(i-(m-1)/2)).concat(b);
 const C=.02*delta**m;
 const prod=x=>p.reduce((s,p)=>s*(x-p),1);
 const dp=x=>p.reduce((s,_,i)=>s+p.reduce((q,y,j)=>i===j?q:q*(x-y),1),0);
 const pert=p.map(x=>zero(y=>prod(y)+C,x-delta/4,x+delta/4));
 const span=Math.max(...pert.map((x,i)=>Math.abs(x-p[i])));
 const f=x=>prod(x)+x*dp(x), q=t=>zero(x=>f(x)+t,(a+b)/2,b+.05);
 const error=Math.abs(q(0)-q(C));
 if(!(span>0&&error>0&&span/delta<.25))throw Error("scale");
 out.push([D,delta,span/delta,error/delta**m].map(x=>+x.toPrecision(7)));
}
console.log(out);
```
