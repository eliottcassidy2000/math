# The Syracuse overload guard reduces to one scalar root

The [height/entropy contact](hadamard_syracuse_guard_entropy_height_exact_contact_20261211.md) identifies where two decoder bounds agree. Here the full tail-overload optimization is solved by one strictly convex scalar equation. It also gives the sparse-density limit of the gap. This is a result about the two bounds, not an identification of the optimal decoder exponent away from contact.

Let \(\alpha>0\), \(r=\alpha/(1+\alpha)\), \(\theta=\log(1/r)\), and \(c=\log(1+\alpha)\). For mean extra-delay budget \(a\), write
\[
 H(a)=(1+a)\log(1+a)-a\log a,\qquad
 I_\alpha(a)=c+\theta a-H(a).
\]
Let \(\alpha_E\) be the unique root \(H(\alpha_E)=\log3\). For \(0<\alpha<\alpha_E\), the overload obstruction exponent in units of \(\log3\) is
\[
 \delta=\inf_{H(a)>\log3}\frac{I_\alpha(a)}{H(a)-\log3}
       =\frac1{x_*}-1,\qquad
 r^{x_*}+\frac13[3(1-r)]^{x_*}=1,\quad 0<x_*<1 .
\]
The extremizing overloaded tail is unique, of density \(a_*=r^{x_*}/(1-r^{x_*})\). As \(\alpha\) increases from zero to \(\alpha_E\), \(\delta\) decreases strictly from infinity to zero and \(a_*\) decreases strictly from 2 to \(\alpha_E\). In particular the optimizing tail does not keep the original density or the special mean one.

## Scalar minimization and monotonicity

For \(t=1+\delta\), the minimum over all \(a>0\) of \(I_\alpha(a)-\delta[H(a)-\log3]\) is
\[
 c+(t-1)\log3+t\log(1-r^{1/t}).
\]
The entropy Legendre transform is attained at \(a=r^{1/t}/(1-r^{1/t})\), by the strictly increasing derivative of the negative entropy. At \(\delta=0\) the minimum is zero and its derivative is \(\log3-H(\alpha)>0\). As \(\delta\) increases that derivative decreases strictly, since the minimizing \(a\) increases, and the expression tends to \(-\infty\). Thus its positive zero is unique and has negative derivative, so its minimizing \(a\) is indeed admissible for the ratio. Dividing the zero equation by \(t\) gives the scalar equation.

For \(F(x,r)=r^x+[3(1-r)]^x/3\), \(F(0,r)=4/3\), \(F(1,r)=1\), and
\[
 F_x(1,r)=(1-r)\log3+r\log r+(1-r)\log(1-r)>0
\]
is equivalent to \(H(\alpha)<\log3\). Since \(F\) is strictly convex in \(x\), the lower root is unique, with \(F_x(x_*,r)<0\). On this domain \(r<1/2\), so \(F_r(x_*,r)>0\); thus \(x_*\) strictly increases with \(r\). To see that \(a_*\) decreases, write \(y=r^{x_*}, z=1-y=[3(1-r)]^{x_*}/3\), and \(A=\log[3(1-r)]\). Differentiating the root gives \(z'/z=A x_*'-x_* /(1-r)\). Substitution for \(x_*'\) shows this is positive exactly when \((1-r)A+r\log r>0\), which is the same entropy inequality above. At \(\alpha_E\), \(F_x(1,r)=0\), so the lower root tends to 1 and \(a_*\to\alpha_E\).

## Gap to the height exponent

When \(0<\alpha<\alpha_c=\log_2(3/2)\), the positive height root \(\beta\) satisfies \(r2^\beta+(1-r)(2/3)^\beta=1\). This entire range lies below \(\alpha_E\), since \(H(\alpha_c)<(1+\alpha_c)\log2=\log3\). Put \(u=r2^\beta\) and \(q=1/(1+\beta)\). The scalar side at \(x=q\) is
\[
 F(q,r)=2^{-\beta q}\big[u^q+(1-u)^q\big]\le1
\]
by concavity, with equality iff \(u=1/2\). Hence \(\delta\ge\beta\). Equality requires \(2^{-\beta}+(3/2)^\beta=2\); strict convexity and the roots 0 and 1 force \(\beta=1\), \(\alpha=1/3\). This is a direct scalar proof of the contact independently obtained by the relative-entropy identity in the cited note. In the sparse limit the separation is not just local:
\[
 \delta=\frac{\log(1/r)}{\log(3/2)}+O(1),\qquad
 \beta=\frac{\log(1/r)}{\log2}+o(1),\qquad
 \delta/\beta\to\frac{\log2}{\log(3/2)} .
\]
Indeed for \(\alpha\to0\) the lower root tends to zero (every fixed interior \(x\) eventually has \(F(x,r)<1\)), so \(r^{x_*}\to 2/3\) and \(x_*\log(1/r)=\log(3/2)+O(x_*)\). This also gives \(a_*\to2\). The height root tends to infinity by testing any fixed positive \(\beta\), so \(r2^\beta\to1\). Near the other endpoint \(\alpha_c\), the height exponent tends to zero but the scalar overload exponent stays positive, since \(\alpha_c<\alpha_E\).

## Replay

Node; the numerical check compares the root with the optimized ratio at 57 densities and checks four approaches to the quadratic contact. Root and monotonicity assertions follow from the exact derivation, not the grid.

```js
const c=Math.log(4/3),uprime=9/8-(3/4)*Math.log(2)/c, coeff=2*uprime*uprime/c;
function calc(a){
 const r=a/(1+a),H=x=>(1+x)*Math.log1p(x)-x*Math.log(x);
 const f=x=>r**x+(3*(1-r))**x/3;
 let l=0,h=(Math.log(-Math.log(r)/Math.log(3*(1-r))*3))/(Math.log(3*(1-r))-Math.log(r));
 if(!(h>0&&h<1))throw Error([a,h]);
 for(let i=0;i<100;i++){let x=(l+h)/2;if(f(x)>1)l=x;else h=x;}
 const x=(l+h)/2,d=1/x-1,w=r**x/(1-r**x);
 l=1e-10;h=2+Math.log2(1/r);
 const g=z=>r*2**z+(1-r)*(2/3)**z;
 for(let i=0;i<100;i++){let z=(l+h)/2;if(g(z)<1)l=z;else h=z;}
 const b=(l+h)/2,I=Math.log1p(a)-w*Math.log(r)-H(w);
 if(Math.abs(d-I/(H(w)-Math.log(3)))>2e-7||b>d+1e-8)throw Error([a,b,d,w]);
 return [b,d,w];
}
for(let i=1;i<=57;i++)calc(i/100);
for(const e of [-1e-4,1e-4,-1e-5,1e-5]){
 const [b,d]=calc(1/3+e);
 if(Math.abs((d-b)/e**2-coeff)>0.006)throw Error([e,b,d,coeff]);
}
console.log({checks:61,coefficient:coeff,meeting:calc(1/3)});
```
