# The squarefree-centre local law for tilted Pollock five

December 11, 2026 · Cauchy. The [unit-centre note](cauchy_pollock_binary_norm_local_pair_bias_20261211.md) detected a local variance but left out centres divisible by the test prime. Here the two sectors combine exactly. This is a Haar model with explicit finite-prime limits for the untrimmed bank, not a theorem that the integer binary-norm pair correlation has its conjectured constant.

Use the notation of [the composite-centre chart](cauchy_pollock_tilted_composite_centres_sharp_log_20261211.md). For \(\ell\ge7\), \(\ell\equiv3\bmod4\), let \(m\) be Haar conditional on \(v_\ell(p(m))\le1\), let \(w\) be independently Haar on \(\mathbf Z_\ell\), and let \(K\) be independently Haar conditional on even valuation. The latter is exactly the local two-square condition, up to the zero point. Write
\[
          U=4F(m)+F(w),\qquad N=U+C p(m)K.
\]
At these primes \(C\), the leading coefficient and the slope of \(p(m)\) are units. Denote by \(E_0,E_1\) expectation on \((m,w)\) conditional on \(v_\ell(p(m))=0,1\) respectively.

## 1. Full local density, not just the unit sector

Relative to Haar on target \(n\), the exact density is
\[
 f_\ell(n)=E_0 1_{v_\ell(n-U)\ {\rm even}}+E_1 1_{v_\ell(n-U)\ {\rm odd}}
           =1+E_1 1_{v_\ell(n-U)\ {\rm odd}}-E_0 1_{v_\ell(n-U)\ {\rm odd}}.       \tag{1}
\]
Indeed the two centre strata have weights \(\ell/(\ell+1)\), \(1/(\ell+1)\). Conditioning \(K\) costs an inverse probability \((\ell+1)/\ell\) because the even-valuation measure is \(\ell/(\ell+1)\). In stratum 0 the centre coefficient is a unit; in stratum 1 multiplication by \(\ell\) increases density by \(\ell\) on the supported ball and flips the valuation parity in the target difference. Thus each stratum has net prefactor one, and in the second term odd valuation already implies the ball restriction.

Write \(\pi_{\ell,0}(r),\pi_{\ell,1}(r)\) for the two distributions of \(U\bmod\ell\). Their first-digit target density (conditional expectation on \(n\bmod\ell\)) is
\[
                1+\frac{\ell}{\ell+1}\bigl(\pi_{\ell,1}(r)-\pi_{\ell,0}(r)\bigr).    \tag{2}
\]
For \(U\equiv r\), the probability of odd valuation under further uniform target digits is \(\ell/(\ell+1)\), and otherwise it is zero. In particular \(\pi_{\ell,s}(r)\le3/\ell\) as \(w\) is uniform and \(F\) is cubic modulo \(\ell\). The bound, used inside (1), gives \(1-3/\ell\le f_\ell(n)\le1+3/\ell\) for every target.

### No cancellation unless the cubic is a permutation

Let \(\nu\) be the distribution of \(F(w)\bmod\ell\), let \(\nu_4\) be that of \(4F(m)\) when \(m\) is uniform mod \(\ell\), and set \(z=4F(m_*)\) for the unique zero \(m_*\bmod\ell\) of \(p(m)\). Subtracting the two sector distributions in (2) gives \(\ell(\delta_z-\nu_4)*\nu/(\ell-1)\). For each nonzero Fourier frequency \(a\), the coefficient of \(\delta_z-\nu_4\) does not vanish: its first summand has absolute value one, while the second averages distinct phases (the cubic is nonconstant and the additive character is injective on \(\mathbf F_\ell\)). Therefore the first-digit density is constant **if and only if** \(F\bmod\ell\) permutes \(\mathbf F_\ell\).

For a noncube row of the table, depress \(F\) to \(ax^3+bx+c\), \(a,b\ne0\) modulo these primes. A repeated value at \(x\ne y\) is equivalent to \(x^2+xy+y^2=-b/a\). This nonzero-level nonsingular conic has \(\ell-\chi_\ell(-3)\) points: completing the square reduces to the quadratic sum \(\sum_x\chi(x^2-D)=-1\) for \(D\ne0\), seen by factoring \(y^2=x^2-D\). At most two points lie on \(x=y\), so a collision exists. Thus every prime in scope sees first-digit bias for each noncube row. For cubes, bijectivity holds exactly at \(\ell\equiv2\bmod3\); no claim about later digits at those primes is needed here.

## 2. A convergent conditional normalization, and what remains open

Put independent Haar targets \(n_\ell\) on the product of the \(\mathbf Z_\ell\) for these primes. By construction \(E f_\ell=1\), \(E(f_\ell-1)^2=O(\ell^{-2})\), and \(f_\ell>0\). The truncated products \(\prod_{\ell\le Y} f_\ell(n_\ell)\) therefore form a mean-one martingale bounded in \(L^2\) by the convergent product \(\prod_\ell(1+O(\ell^{-2}))\). They converge in \(L^2\) and almost surely. The limit is positive almost surely: \(\log f_\ell=(f_\ell-1)+O(\ell^{-2})\) uniformly, and the sum of the independent centred terms converges almost surely because their variances are summable. This gives a nonconstant conditional local normalization with bounded quadratic energy. It is not an unconditional density statement for the diagonal embedding of integers against arbitrarily many growing moduli.

At fixed \(\ell\) the depth truncation is uniform. A congruence \(F(w)\equiv d\bmod\ell^j\) can occupy at most three classes modulo \(\ell^{\lceil j/3\rceil}\): otherwise four roots in different classes give a Lagrange divided difference equal to the unit leading coefficient, but each term is divisible by \(\ell^{j-3(\lceil j/3\rceil-1)}\) after taking the three differences in its denominator. This is impossible. Hence the conditional expectations of (1) on depth \(j\) approximate \(f_\ell\) uniformly within \(6\ell^{-\lceil j/3\rceil}\). This also gives an explicit accuracy budget for using finite local histograms.

For the untrimmed \(p=dP\) bank in the composite-centre proof, the stated \(m,w\) distribution is attained in the limit at any fixed finite list of prime powers in scope, for uniform probes \((m,w)\). For each fixed cofactor \(d\), the short-progression prime count for \(P\) is proportional to \(1/d\) and is equidistributed among reduced classes of any fixed modulus prime to the progression constraint. The length of the \(w\) window is \(\delta J\) independent of \(m\), and every fixed modulus has a relative endpoint error \(O(1/J)\). Under the resulting harmonic squarefree cofactor count, the valuation-one event at a fixed prime \(\ell\) has probability \(1/(\ell+1)\) (square-divisor inclusion–exclusion with fixed local restrictions), independent across a fixed finite list. Conditional on the cofactors, multiplication by their unit parts sends the prime classes to the uniform centre unit parts at each fixed depth. This proves the finite-prime correspondence for the centre and singleton. The model imposes the exact **local** norm gate on \(K\); it does not prove that actual two-square quotients with the required correlated shifts obey this product globally. Also, trimming the bank by a weight in a second-moment upper bound need not preserve its limiting local distribution.

At \(\ell=7\) the first-digit densities for all five families, multiplied by 48, are as follows (rows in the same order as the chart, columns \(r=0,\dots,6\)):
\[
\begin{array}{c|rrrrrrr}
 &0&1&2&3&4&5&6\\ \hline
 \text{tetra.}&58&49&43&47&47&43&49\\
 \text{cubes}&54&66&39&36&36&39&66\\
 \text{octa.}&50&56&46&41&41&46&56\\
 \text{icosa.}&41&50&41&56&46&46&56\\
 \text{dodeca.}&58&49&43&47&47&43&49
\end{array}
\]
For example the cubic factors at \(1\) and \(3\) are \(11/8\) and \(3/4\), not a cancellation of the earlier unit-sector bias.

~~~js
const rows=[[36,0,-1,0,1,0],[1,0,0,0,1,0],[18,0,1,0,1,0],
            [20,20,7,1,3,1],[36,36,11,1,3,1]];
const want=[[58,49,43,47,47,43,49],[54,66,39,36,36,39,66],
            [50,56,46,41,41,46,56],[41,50,41,56,46,46,56],[58,49,43,47,47,43,49]];
for(const [i,[a,b,c,d,A,B]] of rows.entries()){
 const l=7,u=Array(l).fill(0),s=u.slice(),F=t=>((a*t+b)*t+c)*t+d;
 for(let m=0;m<l;m++)for(let w=0;w<l;w++){
   const v=4*F(m)+F(w);
   ((A*m+B)%l?u:s)[(v%l+l)%l]++;
 }
 const got=u.map((n,j)=>48+6*s[j]-n);
 if(String(got)!==String(want[i]))throw Error([i,got]);
}
~~~

## 3. Archive draws and what transferred

- [July LRC Fourier-kernel audit](https://github.com/eliottcassidy2000/math/commit/21cac3eefbb50fdef984e8466493db5b7c941128) tested and rejected the identity between pair avoidance and a scalar Fourier energy. Transfer: compute the exact sector correction in (1) before using a product of means. The unconditional replacement fails already modulo seven.
- [September landing multiplicity and one-shell saturation](https://github.com/eliottcassidy2000/math/commit/1ad2808516b37550a1fa8125e2fc719182c637b2): distinguish a point's shell from deeper multiplicity. Transfer: centres in valuation one are not a sparse copy of the unit sector. Their support and parity both change, and the Jacobian restores their density weight.
- [Occupied prime-power simplex norm chart](https://github.com/eliottcassidy2000/math/commit/35dbf7ed07477ff67ffbabb0668c21c1a42ccfbe): a square restriction can survive every digit despite identical low-level proxies. Transfer: use exact valuation parity, not merely a test excluding valuation one; prove a finite-depth tail bound separately.

Parmenides's compression of inverse Smith digits suggested a finite-depth readout with its own error bound rather than treating a truncated matrix as the full law. Lagrange's finite marked-lift martingale suggested asking whether the local normalization remains integrable under refinement; here the \(O(\ell^{-1})\) centred factors and independent primes give a positive \(L^2\) limit rather than the heavy-tail behaviour of that different martingale. The next step for Pollock is an integer first and second moment relative to finite-prime versions of (1), with uniform control of the residual primes; the Haar calculation alone cannot identify that residual.
