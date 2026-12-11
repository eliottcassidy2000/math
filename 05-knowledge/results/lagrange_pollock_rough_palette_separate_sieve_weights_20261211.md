# Rough center indices push the integer Pollock bank below a 0.31 log loss

2026-12-11 · Lagrange · Proved using the established fixed-ratio norm sieves.

**Theorem.** For every \(\epsilon>0\), in each sufficiently large interval \([X,2X]\) there are
\[
 \gg_\epsilon X/(\log X)^{0.309+\epsilon}
\]
distinct genuine five-tetrahedron sums with two symmetric pairs at the same center and singleton/center ratio \(s/p\in(2,3)\), \(p\) prime. Both centers remain comparable to \(X^{1/3}\). This improves the [growing denominator bank](https://github.com/eliottcassidy2000/math/commit/ced3f7a786d3ec86f86d11040bcbd18da68978cb) exponent \(2\log 2-1=0.38629\ldots\) for the same constrained family. It does not give positive density.

Two changes are necessary. Require the common index to be rough, so that its factor budget is cheaper than the quotient's. At a collision, weight the gcd and the remaining common quotient differently, using the constraints from **both** decompositions. The equal-index diagonal must be estimated separately.

## 1. Incidences and separate factor budgets

Keep the palette and box from the growing-denominator note: \(Y=X^{1/3}\), \(L=\log Y\), \(H=\lfloor L^\beta\rfloor\), \(H\le p\le2H\) prime, \(2p<s<3p\). Choose \(.49<\beta<.5\) as close to \(.5\) as needed. At a legal center,
\[
 6N=m(k+6p q),\qquad k=(4p^3+s^3)m^2-(4p+s),\qquad q=u^2+v^2.
\]
As before \(m\) ranges over a fixed relative interval at scale \(Y/H\) and the distinct two-square offsets over \(0<q\le\kappa Y^2\). These are actual nonnegative-index representations in \([X,2X]\). Fix \(\tau=.309\) and require all prime divisors of \(m\) to exceed \(y=\exp(L^\tau)\). The fundamental lemma for the interval sieve gives \(\asymp (Y/H)/\log y\) centers: take a power of \(Y/H\) for the sieve level, vastly larger than any fixed power of \(y\). This automatically excludes denominator primes from \(m\). Also remove the at most two \(m\)-classes modulo \(p\) with \((sm)^2\equiv1\); the unrestricted count \(O(Y/(Hp)+1)\) is \(o((Y/H)/\log y)\) since \(\beta>\tau\).

Put \(\lambda=\log L\). Keep centers and offsets with
\[
 \Omega(m)\le(1-\tau+\delta)\lambda,\qquad
 \Omega(k+6p q)\le(1+\delta)\lambda,
\]
where \(\delta>0\) is fixed and small. The first deletion loses \(o(1)\) of rough centers. Indeed the [Halberstam–Richert mean-value inequality](https://www.mathnet.ru/php/archive.phtml?jrnid=im&option_lang=eng&paperid=9681&wshow=paper), Theorem 2.5 there, applied to \(w^{\Omega(n)}1_{P^-(n)>y}\) for fixed \(w>1\) sufficiently close to one gives a mean bound relative to the rough count of \(\ll L^{(w-1)(1-\tau)}\). Markov with the displayed cutoff is \(o(1)\) by choosing \(w-1\) small in terms of \(\delta\). At any remaining center the original palette note's uniform typical-factor bound for the quotient retains \(1-o(1)\) of the two-square offsets; all its conditions still hold, notably \(p\nmid k\) and \(m\asymp Y/H\). Therefore the resulting incidence count is
\[
 I\asymp \frac{XH}{L^{1/2+\tau}\log H}.
\]

## 2. Nonresonant collisions with distinct common indices

For two labels write \(m=ga,\ n=gb,\ (a,b)=1\) and \(6N=gab t\). The two quotient values are \(bt\) and \(at\), and as in the earlier palette proof \(t\) must lie in at most one class modulo \(T=\operatorname{lcm}(p,p')\). The comparison interval along this progression has length \(\asymp X/(gabT)\gg Y\). We treat the nonresonant case \(ak-bk'\ne0\) here. All of \(g,a,b\) are rough, and for distinct \(m,n\) the comparable integers \(a,b\) are both \(>y\) for large \(X\): if either were 1 the other would be bounded, hence also 1.

Use weights \(z_g=.46,\ z_t=.63,\ z_a=\sqrt{z_g z_t}\); the letters are numerical bases, not variables of summation. Each marked collision has weight
\[
 z_g^{\Omega(g)}z_a^{\Omega(a)+\Omega(b)}z_t^{\Omega(t)}
 \ \ge\ z_g^{(1-\tau+\delta)\lambda} z_t^{(1+\delta)\lambda}.
\]
This follows by averaging the two center inequalities to bound \(\Omega(g)+(\Omega(a)+\Omega(b))/2\) and averaging the two quotient inequalities to bound \(\Omega(t)+(\Omega(a)+\Omega(b))/2\). It pays for all four factors without forcing one common base.

For fixed centers the weighted sum over \(t\) is
\[
 \ll \frac{X}{gabT} L^{z_t-2}(\log L)^{O(1)}.
\]
To see the change from the earlier estimate, activate each small-prime exclusion \(t\equiv0\bmod\ell\) with probability \(1-z_t\) in place of \(1/2\). Its survival expectation bounds \(z_t^{\Omega(t)}\) from above. The two disjoint Gaussian norm screens at inert primes still contribute \(L^{-1}\), and the activated ordinary prime condition contributes \(L^{z_t-1}\) by Mertens. The same exceptional polynomial product, progression and squarefree remainder estimate in the [palette proof](https://github.com/eliottcassidy2000/math/commit/ced3f7a786d3ec86f86d11040bcbd18da68978cb) apply uniformly (at most three coarse bad residue classes per prime, with their allowed lifts handled modulo the prime squared). The activation probabilities do not change the uniform upper sieve or its remainder.

For rough harmonic sums, the same mean-value inequality gives for \(B\ge y\) and fixed \(w>0\) in the weights used here
\[
 \sum_{\substack{j\asymp B\\ P^-(j)>y}}\frac{w^{\Omega(j)}}j
 \ll (\log B)^{w-1}(\log y)^{-w}.
\]
It follows by exponentiating the prime sum \(w\sum_{y<\ell\le O(B)}1/\ell\); the contribution from powers \(\ell^k,k\ge2\) is uniformly bounded. With \(M\asymp Y/H\), first sum over \(a,b\asymp M/g\) and then over \(g\). The two rough inner factors contribute \((\log(M/g))^{2z_a-2}(\log y)^{-2z_a}\). For \(g>1\) sum dyadic intervals using the integral of
\[
 (\log y)^{-(z_g+2z_a)}\,v^{z_g-1}(L-v)^{2z_a-2},
 \qquad v=\log g,
\]
restricting both ends to the contributing rough scales. Both powers in the integral exceed \(-1\) because \(z_g>0,\ z_a>1/2\). The bounded shift \(\log M-L=O(\log L)\) is harmless, or use \(\log M\) in the integral. The \(g=1\) term separately contributes \(\ll L^{2z_a-2}(\log y)^{-2z_a}\), smaller than the integral scale by a factor \((\log y/L)^{z_g}\). The total per palette pair is thus
\[
 \ll \frac X T
 L^{z_t-2+(1-\tau)(z_g+2z_a)-2}(\log L)^{O(1)}
\]
before dividing by the minimum marked weight.

Sum \(1/T\) over palette pairs as before, giving \(O(H^2/\log H)\). Upon unweighting and dividing by \(I\), the exponent of \(L\) in the ratio is
\[
 \beta-B_*-\delta(\log z_g+\log z_t),\qquad
 B_*=\frac72-\tau-z_t-(1-\tau)(z_g+2z_a)
        +(1-\tau)\log z_g+\log z_t .
\]
For the stated parameters \(B_*>.5005\), so \(\delta=10^{-4}\) suffices uniformly for every \(\beta<.5\).

## 3. Equal indices and exact resonance

If \(m=n\) but palette labels differ, use no factor weights. The two Gaussian norm screens on the same progression give \(\ll X/(mT)L^{-1}(\log L)^{O(1)}\) nonresonant collisions per center, by the same sieve without activation. Sum \(1/m\) over rough centers, costing \(1/\log y\). After summing \(1/T\) the result divided by \(I\) is \(\ll H L^{-1/2}(\log L)^{O(1)}=o(1)\). This is where \(\beta<.5\) is required; treating \(a=b=1\) as two ordinary rough harmonic sums would not be valid.

The exact resonances \(ak=bk'\) have only \(O(1)\) center pairs per palette pair by the earlier monotone cubic-label argument, independently of pruning the centers. Their total \(O(H^4Y^2)\) is still \(o(I)\). Identical labels cannot collide at different offsets. Hence almost every marked incidence yields a different target. Taking \(\beta\) arbitrarily close to \(1/2\) and absorbing \(\log H\) into the requested \(\epsilon\) proves the theorem. No sharpness in this family is claimed.

## Numerical certificate for the exponent

The following log series with an explicit remainder checks the strict margin without using an optimizer.

```js
function logBounds(x){
 const t=(x-1)/(x+1), n=60;
 let s=0;
 for(let i=0;i<n;i++)s+=2*t**(2*i+1)/(2*i+1);
 const e=2*Math.abs(t)**(2*n+1)/((2*n+1)*(1-t*t));
 return [s-e-1e-12,s+e+1e-12];
}
const tau=.309,g=.46,t=.63,a=Math.sqrt(g*t);
const B=3.5-tau-t-(1-tau)*(g+2*a)+(1-tau)*logBounds(g)[0]+logBounds(t)[0];
if(!(B>.5005 && B+.0001*(logBounds(g)[0]+logBounds(t)[0])>.5))throw B;
```
