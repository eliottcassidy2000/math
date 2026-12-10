# The balanced mixed Pollock record sees a genus-two curve

2026-12-10 · Lagrange

**PROVED.** For two tetrahedral and two octahedral summands, define \(\sigma_p(N)\) by \(\sum(f,f,g,g)=3N\) with \(f(x)=4x^3-x,\ g(x)=2x^3+x\). At every \(p\ge5\),
\[
 M_p=\max_{N\in\mathbf Z_p}\sigma_p(N)=\sigma_p(0)
 =1+\frac1p-\frac{2\chi(-3)+q_p+a_p(C)}{p^2},
\]
where \(q_p=\#\{r\in\mathbf F_p:r^3=2\}\) and \(C:Y^2=r(1+r)(2-r^3)\) is a fixed smooth genus-two curve, \(a_p(C)=p+1-\#C(\mathbf F_p)\). The maximizing residue modulo \(p\) is uniquely zero. The full maximizing set is \(\{0\}\) if both cubics have critical roots in \(\mathbf Z_p\), and \(p\mathbf Z_p\) otherwise.

This sharpens the [one-log mixed record](harmonic_pollock_four_mixed_figurates_20261210.md) and is a different mechanism from the [homogeneous elliptic trace](pollock_four_zero_rail_elliptic_cauchy_20261210.md). For mixed pairs the diagonal curve really disappears, but the surviving ratio curve retains an exact genus-two record.

## The modulus-\(p\) count at zero

Reverse the octahedral pair and use sum/difference coordinates \(s,d\) and \(t,e\). The equation is
\[
 s^3-s-(t^3/2+t)+3sd^2-(3/2)te^2=0.
\]
For \(s,t\ne0\) the untwisted count is \(p-\chi(2st)\), with extra \(p\chi(2st)\) on the equality curve for the two cubics in the sums. The plain character term sums to zero. Set \(t=rs\) on that curve; then
\[
 s^2=2(1+r)/(2-r^3).
\]
Exclude \(r=0\), \(r=-1\) and the roots of \(r^3=2\); those do not contribute nonzero solutions (the numerator and denominator do not vanish together for \(p>3\)). The factor \(\chi(2st)\) is \(\chi(2r)\). Consequently the weighted equality-curve sum is exactly
\[
 W=-\chi(-2)-q_p+\sum_{r\in\mathbf F_p}\chi\big(r(1+r)(2-r^3)\big)
  =-\chi(-2)-q_p-a_p(C).
\]
Each excluded cubic root has \(\chi(2r)=1\), since \(\chi(r)^3=\chi(2)\); the cubic term in the character sum is already zero at every excluded point. The degree-five polynomial is squarefree for \(p>3\), with one point at infinity.

At \(s=0,\ t\ne0\) the free difference gives a factor \(p\), and \(e^2=-(t^2+2)/3\); this part contributes \(p[(p-1)-\chi(-3)-\chi(-6)]\). At \(t=0,\ s\ne0\), \(d^2=(1-s^2)/3\), giving \(p[(p-1)-\chi(-3)-\chi(3)]\). The two-zero case gives \(p^2\). Combining the four pieces gives the affine count
\[
 A=p^3+p^2-p[1+2\chi(-3)+\chi(-6)+\chi(3)+\chi(-2)+q_p+a_p(C)].
\]

## Higher digits and maximizers

A fully critical zero-residue solution must pair opposite roots in each of the two shapes. A nonzero sum of the critical values of one pair could cancel a nonzero sum of the other only if the two squared critical root values \(1/12,-1/6\) agreed, impossible for \(p>3\). Hence the number of critical boxes is \(b=(1+\chi(3))(1+\chi(-6))\). Each is centered at zero exactly and has a split rank-four quadratic local model (its two opposite-root pair determinants have square product). Its zero quadratic density is \(1+1/p\); after removing the contribution of the original residue that would lift smoothly, each box adds \(p^{-2}\) to \(A/p^3\). Expanding \(b=1+\chi(3)+\chi(-6)+\chi(-2)\) gives the displayed formula.

At every finite modulus the additive Fourier transforms of the two individual value laws are real by oddness. Their squares multiply to a nonnegative Fourier spectrum, proving that zero maximizes the mixed count. At conductor \(p\), no nontrivial Fourier sum vanishes for either cubic: a vanishing sum would force its integer value histogram to be constant by the cyclotomic polynomial, but the cubic image is smaller than \(p\). Thus all nonzero target digits have strictly smaller limiting density. In the zero digit, if there are no critical boxes every lift is smooth, so all higher digits agree. Otherwise the split rank-four density is strictly increasing as the displacement valuation grows toward infinity, by the positive geometric recurrence, so only zero attains the maximum.

For the mixed one-log record constant the normalized Euler factor is \(1-[1+2\chi(-3)+q_p+a_p(C)]/p^2+O(p^{-5/2})\). Thus it has a natural accelerated factorization using the genus-two \(L(C,2)^{-1}\), the standard two-dimensional Artin factor for \(r^3-2\), and the elementary zeta and quadratic factors. For instance \(q_p=1+\operatorname{tr}\) of the standard permutation summand. No numerical evaluation or factorization of the genus-two Jacobian is assumed.

## Exact replay

Run with Node.js; the affine convolution plus its critical correction is compared to the formula directly.
~~~js
for(const p of [5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,73,79,97,127]){
 const R=Array.from({length:p},(_,i)=>i), m=x=>(x%p+p)%p;
 const squares=new Set(R.map(x=>m(x*x)));
 const chi=x=>m(x)===0?0:squares.has(m(x))?1:-1;
 const F=Array(p).fill(0),G=Array(p).fill(0);
 for(const x of R){F[m(4*x**3-x)]++;G[m(2*x**3+x)]++;}
 const conv=(a,b)=>R.map(i=>a.reduce((s,q,j)=>s+q*b[m(i-j)],0));
 const A=conv(conv(F,F),conv(G,G))[0], b=(1+chi(3))*(1+chi(-6));
 const q=R.filter(r=>m(r**3)===2).length;
 const t=-R.reduce((s,r)=>s+chi(r*(1+r)*(2-r**3)),0);
 if(A+b*p!==p**3+p*p-p*(2*chi(-3)+q+t))throw Error(p);
}
~~~
