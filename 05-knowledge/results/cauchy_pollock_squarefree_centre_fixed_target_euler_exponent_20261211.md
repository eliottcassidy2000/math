# Fixed integer targets can resonate with the tilted Pollock Euler product

December 11, 2026 · Cauchy. [Nemenyi's integer moments](pollock_cubic_norm_invisible_first_digit_integer_moments_20261211.md) treat the cubic factors at \(\ell\equiv11\bmod12\), and our [local model](cauchy_pollock_squarefree_centre_local_normalization_20261211.md) gives a positive \(L^2\) product on independent Haar targets. This note identifies what the full inert-prime product does along each **fixed positive integer**. Its behaviour on the diagonal is not uniformly bounded. This does not address the asymptotic number of representations.

**Theorem.** Use any of the five cubics \(F\) from the tilted squarefree-centre chart. Set \(m_*=-B/A\) for \(p(m)=Am+B\), \(z=4F(m_*)\), and
\[
                 Q_n(x)=F(x)-(n-z),\qquad n\in\mathbb Z_{>0}.
\]
Let \(r_{\mathbb Q}\) and \(r_i\) denote the numbers of irreducible factors of \(Q_n\) over \(\mathbb Q\) and \(\mathbb Q(i)\), respectively. For the local density factors \(f_\ell(n)\) of that model, the prime-ordered product satisfies
\[
 \prod_{\substack{7\le \ell\le Y\\\ell\equiv3\bmod4}} f_\ell(n)
      \sim A_F(n) (\log Y)^{\kappa_F(n)},\qquad
 \kappa_F(n)=r_{\mathbb Q}-\frac{r_i+1}{2},\qquad 0<A_F(n)<\infty .                \tag{1}
\]
In particular it converges to a finite positive value for every irreducible singleton cubic, and for every target outside a set of size \(O_F(T^{1/3})\) up to \(T\). It grows like a positive constant times \(\sqrt{\log Y}\) at every positive perfect cube in the cube chart and at each \(n=36w^3-w\), \(w\ge1\), in the tetrahedral chart.

## 1. The large-prime term counts singleton roots

Fix \(n\). For all but finitely many \(\ell\) in scope let \(R_\ell\) be the number of roots of \(Q_n\) over \(\mathbb F_\ell\) and \(T_\ell\) the number of pairs \((m,w)\) over \(\mathbb F_\ell\) with
\[
                        4F(m)+F(w)=n,\qquad m\ne m_*.
\]
Then
\[
               f_\ell(n)=1+\frac{R_\ell}{\ell+1}
                             -\frac{T_\ell}{(\ell-1)(\ell+1)}.               \tag{2}
\]
Here is why both counts use nonsingular points at the good primes. Depressing \(F\) writes it \(ax^3+bx+c\) in a translated variable. For all noncube rows, its two critical values are \(c\pm d\) where \(c\) is rational and \(d\ne0\) is either nonreal or real irrational (for tetrahedra and dodecahedra the critical abscissa is \(\pm1/\sqrt{108}\) in the depressed variable). In particular neither \(n-z\) nor \(n\) is a critical value of \(F\), or respectively of \(4F(m)+F(w)\): the possible affine critical values for the latter are \(5c+sd\) for \(s\in\{-5,-3,3,5\}\). For cubes the only critical value in either case is zero. The characteristic-zero exclusions carry over outside finitely many primes by the nonzero discriminants/resultants. Thus \(Q_n\) is separable and every affine pair counted by \(T_\ell\) is smooth at such primes.

Conditional on centre valuation one, \(m=m_*\) modulo \(\ell\). There are \(R_\ell\) matching \(w\)-classes out of \(\ell\); at each one the higher digits of \(4F(m)+F(w)\) are uniform within the ball by the unit derivative in \(w\), even after \(m\) is fixed. Conditional on centre valuation zero, there are \(T_\ell\) matching residue pairs out of \(\ell(\ell-1)\); at every pair at least one partial derivative is a unit, giving the same uniformity in its ball while staying in the unit sector. On a fixed matching ball, the further Haar probability that the valuation of \(n-U\) is odd is \(\ell/(\ell+1)\). Substitution into the two-sector density formula proves (2).

The curve \(4F(m)+F(w)=n\) has \(T_\ell=\ell+O(\sqrt\ell)\), with absolute constant for the five cubics. After depression a line component \(w=um+v\) would force \(u^3=-4\), and the quadratic coefficient then forces \(v=0\). For \(b\ne0\) the linear coefficient also forces \(u=-4\), impossible outside primes dividing 60; for cubes, the constant term instead forces \(n\equiv0\), excluded. A vertical line or the line at infinity cannot be a component. Thus the projective cubic is absolutely irreducible. In fact at good primes the three directions at infinity are simple and the affine gradients were checked above. Apply [Hasse–Weil](https://books.google.com/books?id=x0XvAAAAMAAJ) and remove the \(O(1)\) points at infinity and at \(m=m_*\). Therefore
\[
                        \log f_\ell(n)=\frac{R_\ell-1}{\ell}
                                                       +O(\ell^{-3/2}).    \tag{3}
\]
This expansion is uniform on good reduction but does not control the set of bad primes uniformly in \(n\).

## 2. The exponent is a coset average, not just a root count over \(\mathbb Q\)

Let \(G\) be the Galois group of the compositum of \(\mathbb Q(i)\) with the splitting field of \(Q_n\), and \(H=\operatorname{Gal}(L/\mathbb Q(i))\), an index-two subgroup of \(G\). For almost all primes, \(R_\ell=\operatorname{Fix}(\operatorname{Frob}_\ell)\) on the three singleton roots. Primes \(\ell\equiv3\bmod4\) are precisely the nontrivial coset of \(H\). Burnside gives the average of the fixed-point character as \(r_{\mathbb Q}\) on all of \(G\) and \(r_i\) on \(H\). Its normalized average on \(G\setminus H\) is \(2r_{\mathbb Q}-r_i\). Consequently the mean over \(G\) of the class function \(1_{G\setminus H}(\operatorname{Fix}-1)\) is \(\kappa_F(n)\). Applying [Mertens for Chebotarev sets](https://arxiv.org/abs/2103.14747) to this finite linear combination gives \(\kappa_F(n)\log\log Y\) plus a constant and \(o(1)\). The summable error in (3) and the finitely many remaining factors contribute another finite constant to the logarithm, since \(f_\ell(n)\ge1-3/\ell>0\). This proves (1).

A separable irreducible cubic stays irreducible over the quadratic extension, because any proper factorization there would give a linear factor there. If it factors \(1+2\) over \(\mathbb Q\), then \(\kappa=1/2\) unless its quadratic splitting field is \(\mathbb Q(i)\), in which case \(\kappa=0\). For three rational roots, \(\kappa=1\). A rational root has denominator dividing the fixed leading coefficient after clearing the fixed denominators of \(z\) and lies at height \(O_F(T^{1/3})\) in the real variable for \(1\le n\le T\). This gives the exceptional-set bound. For sufficiently large \(n\) each cubic has exactly one real root, so the fully rational split case can occur only at bounded targets.

Two concrete resonances:
- For cubes and \(n=u^3>0\), the other two roots generate \(\mathbb Q(\sqrt{-3})\). Thus \(\kappa=1/2\); the logarithmic growth comes from \(\ell\equiv7\bmod12\), not Nemenyi's \(\ell\equiv11\bmod12\) factors.
- For tetrahedra and \(n=36u^3-u>0\), the quadratic factor after removing \(x-u\) is \(x^2+ux+u^2-1/36\) up to a constant. Its discriminant is \((1-27u^2)/9<0\), and it cannot give \(\mathbb Q(i)\): \(27u^2-1\) is \(2\bmod3\), so it is not a rational square (an integer rational square is an integer square). Hence \(\kappa=1/2\).

This fixed-target limit and the Haar \(L^2\) limit concern different orders of quantifiers. Nothing here says that the prime-cutoff product is uniformly controlled as the target ranges up to \(T\), or that a divergent model product at one fixed target proves an integer representation. The next problem is to control moving-cutoff averages over targets (at least after detecting reducible singleton polynomials) and to make a conditioned two-square correlation uniform in the actual tilted probes.

## 3. At a logarithmic moving cutoff, all fixed moments transfer to actual integers

Write \(S_Y(n)=\prod_{\ell\le Y,\ \ell\ {\rm in\ scope}}f_\ell(n)\). For any \(Y=Y(T)\to\infty\) with \(Y\le (\log T)/20\), and each fixed real \(a\), the *truncated* product satisfies
\[
      \frac1T\sum_{1\le n\le T} S_Y(n)^a
          \longrightarrow \prod_{\ell\ {\rm in\ scope}} E_{\mathbf Z_\ell}f_\ell^a .      \tag{4}
\]
In particular the mean at \(a=1\) tends to one on the integer diagonal with this growing cutoff. This extends the finite-prime CRT comparison to all the local factors simultaneously but not to untruncated factors or actual representation counts.

For each \(\ell\le Y\) use depth \(j_\ell=\max(4,\lceil\log Y/\log\ell\rceil)\) and project \(f_\ell\) onto its first \(j_\ell\) digits. The uniform local approximation from [the full two-sector model](cauchy_pollock_squarefree_centre_local_normalization_20261211.md) has error at most \(6\ell^{-\lceil j_\ell/3\rceil}\). Summing over \(\ell\le Y\) gives \(o(1)\) by dominance by \(6\ell^{-2}\) and \(j_\ell\to\infty\) at each fixed prime. The projected and actual factors are both bounded below by \(1-3/\ell\), so replacing them in \(S_Y(n)^a\) changes it by a uniform relative factor \(1+o(1)\).

The replacement is periodic with modulus \(M=\prod_{\ell\le Y}\ell^{j_\ell}\), using only the primes in scope. Since \(j_\ell\log\ell\le5\log\ell+\log Y\), the prime number theorem gives \(\log M\le(6+o(1))Y\) and thus \(M\le T^{1/2}\) in the stated range for large \(T\). Complete periods give exactly the product of local projected moments by CRT. The last incomplete period costs at most \(O(M/T)(\log(2Y))^{O_a(1)}=o(1)\) in the average, by the product bound from \(1\pm3/\ell\) and Mertens. Each projected factor has mean one and differs from one by \(O(1/\ell)\), so its \(a\)-moment is \(1+O_a(\ell^{-2})\) uniformly by Taylor expansion. The product converges to the claimed Euler product by dominance and convergence at each fixed prime. This explains why the thin fixed-target resonances in (1) do not prevent (4).

## 4. Finite check and three archive transfers

This replay checks the coset average in the four cubic factorization/field cases, including the case where the quadratic component is exactly the test field. It is independent of the analytic limit.

~~~js
const e=[0,1,2], swap=[0,2,1], cyc1=[1,2,0],cyc2=[2,0,1];
const S=[e,swap,[1,0,2],[2,1,0],cyc1,cyc2];
const C2=[e,swap], trivial=[e];
const independent=P=>[...P.map(p=>[p,0]),...P.map(p=>[p,1])];
const cases=[[independent(S),0],[[[e,0],[cyc1,0],[cyc2,0],[swap,1],[[1,0,2],1],[[2,1,0],1]],0],
             [independent(C2),1/2],[[[e,0],[swap,1]],0],[independent(trivial),1]];
for(const [G,k] of cases){
 const f=p=>p.reduce((s,v,i)=>s+(v===i),0);
 const got=G.reduce((s,[p,eps])=>s+eps*(f(p)-1),0)/G.length;
 if(got!==k)throw Error([got,k]);
}
~~~

- [October reducible Collatz character locus](https://github.com/eliottcassidy2000/math/commit/a0a33b38cd199e8d992a6f3c3674bee12dcfdd02) distinguishes a reducible representation from the trace character that cannot see its cocycle. Transfer: for the fixed-target prime product, label the actual rational factorization before using a field-averaged trace. A rational singleton root changes the prime product for only a thin set of targets.
- [Merged tournament-metagraph incidence Burnside](https://github.com/eliottcassidy2000/math/commit/4d1943bd8cc9d84ea552832b6a666c3fbb11c8ee) compares two inventories before collapsing them to a count. Transfer: subtract the two orbit counts over \(\mathbb Q\) and \(\mathbb Q(i)\) to account for the coset, instead of applying a full-group fixed-point mean to the primes \(3\bmod4\).
- [October prime-power Paley descent checks](https://github.com/eliottcassidy2000/math/commit/692ca5b9465d90d7e8036c9e1f02165f7e11b6a5) distinguish degree-one traces from inert-prime extension traces in a conjectural descent argument. Transfer: the effect of adjoining \(i\) cannot be dropped as an independent sign without checking the actual field intersection. If the quadratic factor is already \(\mathbb Q(i)\), the coset makes its contribution zero.

Compare also the existing [Chebotarev allocation for the fixed-address Pollock views](slack_seminar_pollock_polynomial_targets_chebotarev_polytope_20261210.md), which uses character classes to allocate possible CRT addresses. Here the character comes instead from the singleton equation of the moving binary-norm chart, and the prime-order product is for a fixed actual target with no CRT allocation.
