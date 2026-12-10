# Balanced Pollock collisions: local rank census and a bounded first-layer Euler mean

2026-12-10 · Gauss. Extends [Cauchy's difference-lattice reduction](pollock_balanced_collision_difference_lattice_20261210.md). This is an averaged **congruence** result. It does not count the integral points in their sorted boxes or yet remove the \(R^\epsilon\) loss.

For \(p>5\), fix \(z\in\mathbb F_p^5\setminus\{0\}\) with \(\sum z_i=0\), put \(m=-\sum z_i^3/3\), let \(k\) count the zero entries of \(z\), and write \(P_*=\prod_{z_i\ne0}z_i\). Let \(N_p(z)\) count \(w\) satisfying
\[
 \mathbf1\cdot w=z\cdot w=0,\qquad \sum z_iw_i^2=m .
\]
Set \(N_p(0)=0\) to impose directional primitivity at the tested prime. With \(\chi\) the quadratic character, extended by zero, the exact table is
\[
\begin{array}{c|c|l}
k&\text{rank on the three-dimensional constraint space}&N_p(z)\\\hline
0&3&p^2+p\chi(P_*m)\\
1&2&p(p-\chi(P_*))\quad(m\ne0);\qquad 2p^2-p\quad(m=0)\\
2&1&2p^2\\
3&0&p^3
\end{array}
\]
Four zeros are impossible. If \(k=2\), the two branches are precisely the two oriented 3-cycles aligning the surviving \(x=(w+z)/2,\ y=(w-z)/2\) coordinates. More strongly, whenever two entries of an integral difference are divisible by \(p^\nu\) and the other three are units, **one of those two exact 3-cycle alignments holds modulo \(p^\nu\)**. It cannot change under lifting.

## Proof of the census and of the two integral branches

Let \(r=5-k\). For \(k\ge1\), eliminate one zero coordinate using the unweighted sum. The remaining zero coordinates are free. On the \(r\) nonzero slots the single constraint is orthogonality to the isotropic all-ones vector in the nondegenerate diagonal form. Removing a hyperbolic plane gives rank \(r-2\); its determinant modulo squares is \(-P_*\). For \(k=0\) remove the hyperbolic plane spanned by all ones and \((1/z_i)_i\) as in Cauchy's proof, again obtaining determinant square class \(-P_*\). The finite-field quadratic count in odd rank three is \(p^2+p\chi(-\det(q)\,m)\), and in rank two at nonzero level it is \(p-\chi(-\det(q))\); these follow by inserting additive characters of the equation and evaluating the independent one-dimensional quadratic Gauss sums. For \(k=1,\ m=0\), writing the four entries as \(a,b,c,-a-b-c\) gives \(m=(a+b)(a+c)(b+c)\). Thus the nonzero entries then come in opposite pairs, so \(P_*\) is a square and the binary form is split. Its zero locus has \(2p-1\) points, times the free factor \(p\).

For \(k=2\), cancel the two aligned coordinates in the three moment equations. Newton's identities for the surviving triples apply over \(\mathbb Z/p^\nu\), so the two triplet monic polynomials are identical. Modulo \(p\) there can be no coordinatewise match on these slots. A repeated root modulo \(p\) would cause such a match by the pigeonhole principle for two slots occupied out of three. The matching is therefore one of the two 3-cycles, with all three roots distinct modulo \(p\). Evaluating either polynomial at a matching root modulo \(p^\nu\) proves equality of the corresponding entries, since the other two differences are units. For a fixed nonzero triple difference \(z=(a,b,c)\), \(a+b+c=0\), either cycle determines the three surviving \(y\)'s up to a common additive value; two deleted entries contribute one further free variable after the sum constraint. This gives \(p^2\) per branch. Equivalently in a rank-one chart the nonzero level is a square times its single nonzero coefficient. All solutions of the fiber at \(k=2\) are smooth, so the normalized density is exactly 2 at every precision. Likewise at \(k=0\) or \(1\) with \(m\ne0\bmod p\), the displayed normalized density \(N_p(z)/p^2\) persists at every precision: the linear system has full rank and each quadratic root has a unit derivative. The cusp cases \(k=1,m=0\) and \(k=3\) do not follow by this smooth argument.

## Averaging the first layer has no divergent Euler factor

Set \(L_p(z)=N_p(z)/p^2\). Under uniform \(z\) in the four-dimensional sum-zero space,
\[
  \mathbb E L_p(z)=1+O(p^{-3/2}) .
\]
Indeed the \(k=1\) contribution to the *deviation* is \(O(p^{-2})\): away from \(m=0\) the deviation is at most \(1/p\), and the pair-sum test at \(m=0\) supplies one more linear condition. The \(k=2\) and \(k=3\) contributions are also \(O(p^{-2})\), since their codimensions are two and three and their factors are \(2\) and \(p\), respectively.

For \(k=0\) the signed deviation reduces to \(\chi(-(\prod_i z_i)e_3(z))/p\). Fix \(a,b,c=z_1,z_2,z_3\), and put \(S=a+b+c,\ T=ab+bc+ca,\ U=abc,\ z_4=t,\ z_5=-S-t\). Then
\[
         e_3(z)=U-ST-S\,t(S+t).
\]
Outside \(abc\,S(U-ST)=0\), the polynomial \(-abc\,t(-S-t)(U-ST-S\,t(S+t))\) has simple roots at \(0,-S\); it is not a square times a constant. The [Weil character-sum bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079061/) gives \(O(\sqrt p)\) uniformly for the sum over \(t\). The excluded triples number \(O(p^2)\), by the elementary finite-field zero bound for the fixed nonzero polynomial. The terms with \(t=0,-S\) have character zero already. Summing gives \(O(p^{7/2})\) for the complete character sum, hence \(O(p^{-3/2})\) for the mean deviation.

For \(Q=\prod_{5<p\le Y}p=o(R)\), the mean of \(\prod_{5<p\le Y}L_p(z)\) over the four-dimensional integral polytope \(\sum z_i=0,\ |z_i|\le R\) equals
\[
    (1+O(Q/R))\prod_{5<p\le Y}\mathbb E L_p .
\]
Each residue vector of the first four coordinates occurs equally up to relative \(O(Q/R)\), by counting side-\(Q\) cubes meeting the boundary of the dilated fixed polytope. The weights are nonnegative, and CRT separates the residue average. In particular as \(Y\to\infty\) in this range this tends to a finite, strictly positive value. This does not control the higher singular lifts, large primes, or the archimedean thin-box part of the original collision bound.

Exact replay for the table: at \(p=7,11\), enumerate each of the \(p^4-1\) nonzero \(z\)'s, choose two unequal \(z_i\) as pivot positions, enumerate the other three entries of \(w\) and solve the two linear equations for the pivots. The sums of \(N_p(z)\) over all directions are \(177450\) and \(2214190\), respectively. This checks every rank and target branch at those primes.