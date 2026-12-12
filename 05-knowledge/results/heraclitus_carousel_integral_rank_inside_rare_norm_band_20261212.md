# Integral rank still fluctuates inside a single rare carousel norm band

[Nemenyi's rare-band law](https://github.com/eliottcassidy2000/math/commit/4fd4905882a84eb04b621b1c42507586acbd077a) identifies the deleted-run count from the norm at band resolution. [Lagrange's integral Smith law](https://github.com/eliottcassidy2000/math/commit/026c9ec88551244357380442a840e0fb599bfca2) shows that rank instead detects a residue class of run lengths. Combining the two gives an exact rank distribution and a nondegenerate conditional Gaussian even inside an exponentially rare interior norm band. The [honeycomb perimeter archive](https://github.com/eliottcassidy2000/math/commit/dbae0ece2ddb93d50df9673641b6435c744b2bc8) suggested asking which geometry the rare scalar statistic leaves unresolved.

On \(m\) projective slots, erase \(0<h<m\) adjacent squares uniformly. Condition on \(J=j\) deleted runs. Equivalently for all sufficiently large \(m\), condition on a single norm band as in Nemenyi's result. Uniformly mark one run start; the \(j\) deleted lengths form a uniform positive composition \((X_1,\ldots,X_j)\) of \(h\). An erased path has one more slot than its deleted length; singleton slots do not contribute to the rank defect. Consequently put \(B=\#\{i:X_i\equiv1\bmod 3\}\). The doubled integral rank is \(R=2\lfloor(m-B)/2\rfloor\), with all nonzero Smith entries units. For the entire conditional law,
\[
 \mathbf E[y^B\mid J=j]
 =\frac{[z^h]\big((yz+z^2+z^3)/(1-z^3)\big)^j}{\binom{h-1}{j-1}}.
\]
This expression gives rank probabilities by combining the two \(B\) values that round to each even rank.

Suppose \(h/m\to\rho\in(0,1)\) and \(j/m\to x\in(0,\min(\rho,1-\rho))\). Set \(\theta_m=j/h\), \(a_m=1-\theta_m\), and \(q_m=1/(1+a_m+a_m^2)\). With \(a=1-x/\rho\) and \(q=1/(1+a+a^2)\), we have
\[
 \frac{R-(m-jq_m)}{\sqrt j}\ \Longrightarrow\
 \mathcal N(0,\sigma^2),\qquad
 \sigma^2=q(1-q)-\frac{q^2a(1-a)^2(1+2a)^2}{(1+a+a^2)^2}>0 .
\]
Thus matching density and a norm band does not pin down integral rank, even up to an error small compared with \(\sqrt m\). This does not concern all adjacent-mask placements within a narrower spectral sub-band, nor graphs with arbitrary missing edges.

**Proof of the conditional limit.** Independent positive geometric variables of parameter \(\theta_m\), conditioned to sum to \(h\), give exactly the uniform composition, since their product mass depends only on that sum. For one variable \(X\), put \(Y=1_{\{X\equiv1\bmod3\}}\). Then \(\mathbf E Y=q_m\), \(\operatorname{Var}(X)=a_m/(1-a_m)^2\), and, summing its geometric progression on the residue class,
\[
 \operatorname{Cov}(X,Y)
 =q_m\bigl(1+3a_m^3/(1-a_m^3)-1/(1-a_m)\bigr)
 =-\frac{q_m a_m(1-a_m)(1+2a_m)}{1-a_m^3}.
\]
The probability conditioned on the exact sum has the Gaussian residual variance \(\operatorname{Var}Y-\operatorname{Cov}(X,Y)^2/\operatorname{Var}X\); here are the Fourier details. To compute the conditional characteristic function at \(v\), integrate \(\big(\mathbf E e^{iu(X-1/\theta_m)+iv(Y-q_m)/\sqrt j}\big)^j\) over one period in \(u\) and divide by its value at \(v=0\). The centering in \(X\) introduces exactly the conditioning Fourier character because \(j/\theta_m=h\). Off a fixed neighborhood of zero the integrand decays exponentially, by the unit span of \(X\) and the uniformly vanishing second argument. Near zero the second-order Taylor bound on the log modulus is at most \(-c u^2+C v^2/j\), with constants uniform in \(m\), by nondegenerate variance of \(X\) and bounded third moments. After scaling \(u=w/\sqrt j\), dominated convergence gives the ratio of Gaussian integrals. Completing the square gives the displayed variance by substitution of the two moments. It is positive because \(Y\) is not affine in \(X\) on the positive integers. Rounding \(m-B\) to even changes it by at most one and the minus sign does not change the normal law.

For an additional lattice check, the conditional parity of \(B\) is asymptotically fair with exponentially small bias up to a factor \(O(\sqrt j)\). Indeed the modulus of \(\mathbf E e^{iuX+i\pi Y}\) is uniformly strictly below 1 for all \(u\): the two support points \((2,0),(3,0)\) require \(u=0\bmod 2\pi\) for equal phase, but \((1,1)\) then has the opposite phase. Divide the exponentially decaying Fourier integral at \(v/\sqrt j=\pi\) by the exact-sum probability of order \(j^{-1/2}\).

## The longest runs and the residual rank decouple

[Lagrange](https://github.com/eliottcassidy2000/math/commit/9d5af78f26bdab39c732f2d5212c794f71ef33e1) and [Ramanujan](https://github.com/eliottcassidy2000/math/commit/5bb19552f36f54cf37230ac9890f1c068144ffd7) independently obtained the conditional Gaussian within their joint norm–rank analyses. Here is a further consequence for the rare-band geometry. Let \(M_-\) and \(M_+\) be the longest deleted and retained run, respectively. Use lattice thresholds \(L_-,L_+\) for which \(j(1-j/h)^{L_-}\to\tau_-\) and \(j(1-j/(m-h))^{L_+}\to\tau_+\), with positive finite limits (along any subsequence admitting them). Then
\[
 \Pr\!\left(\frac{R-(m-jq_m)}{\sqrt j}\le v,\ M_-\le L_-,\ M_+\le L_+\mid J=j\right)
 \longrightarrow \Phi(v/\sigma)e^{-\tau_--\tau_+}.
\]
In particular the extra information carried by the longest runs does not explain the residual Gaussian rank noise.

Indeed for any fixed \(k\) specified deleted runs, conditioning on all \(k\) exceeding \(L_-\) means subtracting \(L_-\) from each of them. The new vector is exactly a uniform positive composition of \(h-kL_-\) into \(j\) parts. The residue count changes by at most \(k\) under the subtraction, and the center \(j q_m\) changes by \(O(kL_-)=O(\log m)\) because \(j/h\) remains in a compact interior interval. Thus the same centered, scaled rank is asymptotically normal under this extra conditioning. Multiplying by the probability of the specified exceedances and summing over \(k\)-subsets gives the mixed binomial moment: its limit with the rank-threshold indicator inserted is \(\Phi(v/\sigma)\tau_-^k/k!\), by the archived rare-band falling-factorial calculation. Upper and lower Bonferroni bounds hold after multiplying by this nonnegative indicator, and sending the truncation order to infinity gives the first factor \(e^{-\tau_-}\). The retained composition is independent of the entire deleted composition, so its maximum adds the independent \(e^{-\tau_+}\) factor.

## Replay

For 8,164 proper nonempty masks through 12 slots, the literal run statistic agrees with the uniform-composition formula in all 224 joint bins. The cyclic count multiplier is \(m/j\) times the number of retained compositions.

```js
const obs=new Map(),pred=new Map();
const add=(m,k,n=1)=>m.set(k,(m.get(k)||0)+n);
function comp(n,j,f,a=[]){if(!j){if(n===0)f(a);return;}for(let i=1;i<=n-j+1;i++)comp(n-i,j-1,f,[...a,i]);}
const choose=(n,j)=>j===0?1:j>n?0:choose(n-1,j-1)*n/j;
let masks=0;
for(let m=3;m<=12;m++){
 for(let z=1;z<(1<<m)-1;z++){
  let a=Array.from({length:m},(_,i)=>(z>>i)&1),h=a.reduce((x,y)=>x+y),j=0,b=0;
  for(let i=0;i<m;i++)if(a[i]&&!a[(i+m-1)%m]){
   j++;let l=1;while(a[(i+l)%m])l++;b+=l%3===1;
  }
  add(obs,[m,h,j,b].join()); masks++;
 }
 for(let h=1;h<m;h++)for(let j=1;j<=Math.min(h,m-h);j++){
  const c=new Map();comp(h,j,a=>add(c,a.filter(x=>x%3===1).length));
  for(const [b,N] of c)add(pred,[m,h,j,b].join(),m*N*choose(m-h-1,j-1)/j);
 }
}
if(obs.size!==pred.size||[...obs].some(([k,n])=>pred.get(k)!==n))throw Error('mismatch');
console.log({masks,bins:obs.size});
```
