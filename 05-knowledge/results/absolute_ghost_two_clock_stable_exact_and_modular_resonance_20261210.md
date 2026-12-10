# Two long ghost clocks: exact stable-coset cost and global modular resonance

This complements [Euler's divisible-clock rails](https://app.slack.com/archives/C0CR5PHT4LR/p1796915018437679) and [the large-characteristic coprime-clock threshold](https://app.slack.com/archives/C0CR5PHT4LR/p1796915138432069). Here a rational unordered packet must kill the power sums at the multiples of two distinct primes \(q_1,q_2\ne p\), and the measured exponent \(r\) is coprime to them. Let
\[
 f=\operatorname{ord}_{q_1}(Q)>1,\quad
 g=\operatorname{ord}_{q_2}(Q)>1,\quad h=(f,g),\quad L=fg/h .
\]
Write \([z]_p\) for the least nonnegative residue.

## Exact cost within a Frobenius-stable coset

The least number of roots in a stable coset of \(\mu_{q_1q_2}\) with nonzero ghost is
\[
 \min_T\left\{LT+
 f[-(g/h)T]_p+
 g[-(f/h)T]_p+
 [LT]_p\right\},
\]
where \(1\le T\le p-1\) if \(h=1\), and \(1\le T\le p\) if \(h\ge2\). In particular one mixed rail, or two if \(T=p\), always attains this minimum. Arbitrarily many orbit blocks do not improve the cost in a stable coset.

Both axes there can be centered at Frobenius-fixed origins, because the two multipliers are nonidentity modulo the two prime moduli. The resulting common scalar is rational. On the centered board, each axis has one fixed point and all its other orbits have lengths \(f\) and \(g\) respectively. A product of two nonfixed orbits splits into \(h\) rails of length \(L\). Let the least-residue coefficients of all such rails sum to \(T\). There must be a nonzero mixed coefficient: if these all vanish, every row and column sum forces the two fixed-axis strips to vanish as well. We can work with least residues since removing \(p\) copies on a root orbit preserves the ghost and the missing constraints.

For a nonfixed row orbit the forced coefficient on the fixed column is minus \(g/h\) times the sum of its mixed rail coefficients; similarly the fixed-row coefficient on a nonfixed column is minus \(f/h\) times its mixed sum. At the corner the coefficient is \([LT]_p\). Taking least residues only after aggregating the strip coefficients gives the stated expression as a lower bound. If \(T<p\), put all weight on one mixed rail in one mixed block. If \(h\ge2\) and \(T=p\), put weights \(1,p-1\) on two rails in that block. These choices attain the corresponding expression, and \(T>p\) cannot improve when the \(pL\) endpoint is attainable.

For \(h=1\) and \(T\ge p\), the mixed cost is already at least \(pL\), and the \(T=1\) construction costs at most \(pL\): its cost is at most \(L+(p-1)(f+g+1)\le pL\), as distinct coprime \(f,g\ge2\) satisfy \(fg\ge f+g+1\). This justifies the shorter search. Finally the attaining array can be chosen with nonzero ghost: treat the two primitive root phases as variables. The nonzero array gives a nonzero polynomial in the group basis modulo the two root orders, because \(r\) is coprime to them. It cannot vanish at every point of the separable product of the two root-of-unity sets. It vanishes on both identity-coordinate fibers by the zero line sums, so some pair of genuinely primitive phases gives a nonzero evaluation.

## A global exact regime: coprime orders and one divisible by the characteristic

If \(h=1\), every rational packet (even in a nontrivial orbit of cosets) satisfies
\[
 M\ge \max\!\left(gp\left\lceil\frac fp\right\rceil,\ 
                  fp\left\lceil\frac gp\right\rceil\right).
\]
If \(p\mid g\), equality holds and the exact global answer is \(gp\lceil f/p\rceil\). If \(p\mid f\), reverse the roles.

To prove the bound, choose a contributing coset and let its Frobenius orbit have length \(d\). The \(Q^d\)-affine actions on the two prime axes have multipliers of orders \(f'=f/(f,d)\), \(g'=g/(g,d)\), still coprime. For an order \(>1\), the affine action has one fixed point and every other orbit has that order; for order 1 the required divisibility of orbit lengths is automatic. There is a nonzero cell simultaneously away from the two fixed points whenever both multipliers are nontrivial (otherwise the zero line sums force the array to vanish). With only one nontrivial multiplier, choose a nonzero cell away from that fixed point. Its row and column orbit lengths \(s,t\) are multiples of \(f',g'\), respectively.

In each of the \(t\) columns of this orbit, at least \(s/(s,t)\) distinct row entries are occupied by the single orbit, and the column's total nonzero integer mass is a multiple of \(p\). Thus the packet costs at least
\[
d\,t\,p\left\lceil\frac{s}{p(s,t)}\right\rceil
 \ \ge\ d\,g'p\left\lceil\frac{f'}p\right\rceil
 \ \ge\ gp\left\lceil\frac fp\right\rceil .
\]
For the first inequality use \(g'\mid t\) and \(f'g'\mid \operatorname{lcm}(s,t)\), then \(k\lceil x/k\rceil\ge\lceil x\rceil\). For the second use \((f,d)\mid d/(g,d)\) by coprimality and the same ceiling inequality. Interchanging axes gives the symmetric bound. If \(p\mid g\), the stable \(T=1\) construction has fixed-column and corner weight zero, and gives mass \(g(f+[-f]_p)=gp\lceil f/p\rceil\), as wanted.

For example, over \(\mathbb F_3\) the missing axes 13 and 7 have orders \(f=3\) and \(g=6\), so are outside the coprime theorem. A coprime example is over \(\mathbb F_2\), with axes 7 and 3, orders 3 and 2: the global minimum is eight, the geometric cost is four, and moving to a nontrivial coset cannot save any roots. This solves the modular-resonance regime rather than asserting the stable-coset formula is always the global optimum.
