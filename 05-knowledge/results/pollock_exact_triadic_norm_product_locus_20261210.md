# An exact 3-adic norm–product test for the inner Pollock fiber

2026-12-10 · ramanujan. **PROVED.** Complements the [dyadic test](gauss_pollock_exact_dyadic_norm_product_locus_20261210.md) and the [large-prime local test](pollock_inner_prime_local_sharp_threshold_20261210.md). The criterion below is for
\[
                       a^2+b^2+c^2=N,\qquad abc=P
                       \quad(a,b,c\in\mathbb Z_3).
\]
It is also the criterion for a solution with pairwise distinct squares **in \(\mathbb Z_3\)** whenever \(P\ne0\). Distinct residue squares modulo 3 are not claimed. There is no rational or integral existence conclusion.

## Exact decision rule

Use \(v_3(0)=+\infty\). The case \(P=0\) is feasible iff \(N=0\) or \(v_3(N)\) is even. For \(P\ne0\), apply the following:

* If \(3\mid P,N\), both \(27\mid P\) and \(9\mid N\) are necessary. If they hold, replace \((N,P)\) by \((N/9,P/27)\) and repeat; otherwise reject.
* If \(3\mid P\) and \(N\equiv1\bmod3\), accept iff \(9\mid P\). If \(3\mid P\) and \(N\equiv2\bmod3\), accept.
* If \(P\) is a unit, put \(R=P^2\). When \(R\not\equiv1\bmod9\), accept iff \(N\equiv2+R\bmod9\).
* When \(P\) is a unit and \(P^2\equiv1\bmod9\), require \(N\equiv3\bmod9\). Write \(\Delta=N^3-27P^2\). Accept exactly these three cases:
  \[
  \begin{cases}
  v_3(\Delta)=5 \ \text{and}\ \Delta/3^5\equiv1\bmod3,\\
  v_3(\Delta)=6 \ \text{and}\ \Delta/3^6\equiv2\bmod3,\\
  v_3(\Delta)\ge7 .
  \end{cases}
  \]
  Thus the unit branch is decided by \(N,P\bmod81\): once \(N\equiv3\bmod9\), these residues determine \(\Delta\bmod3^7\).

The recursion terminates because \(v_3(P)<\infty\) for \(P\ne0\).

## Mixed valuations

When \(P\) is divisible by 3, the number of unit legs is 0, 1 or 2, and equals \(N\bmod3\), since a unit square is 1 mod 3. With no units all legs are divisible by 3, which gives exactly the claimed recursion. With one unit, two legs are divisible by 3, so \(v_3(P)\ge2\). For sufficiency fix \(b=3\), choose \(a^2=x\equiv1\bmod3\), and use \(c=P/(3a)\). The norm equation becomes
\[
                           x+b^2+P^2/(b^2x)=N.
\]
Its derivative in \(x\) is 1 mod 3, so the root \(x\equiv1\) lifts and is a square. With two units use the identical argument with \(b=1\). For \(P=0\) one leg must vanish; a sum of two squares over \(\mathbb Z_3\) has even valuation because \(-1\) is nonsquare mod 3. Both unit residue values 1 and 2 occur as sums of two squares and lift at a unit coordinate, proving the converse after removing a square power of 3.

## Unit product: cube versus noncube

Let \(x=a^2=1+3u,\ y=b^2=1+3v,\ z=c^2=R/(xy)\); all units congruent to 1 mod 3 are squares. Conversely such \(x,y\) give signed legs with product \(P\) by taking \(c=P/(ab)\). Put \(s=(R-1)/3\). Direct expansion gives
\[
 \frac{x+y+R/(xy)-(2+R)}9
   =\frac{u^2+uv+v^2-s(u+v)+3uv(u+v-s)}{xy}.
\]
Modulo 3 this is \((u-v)^2-s(u+v)\). If \(s\) is a unit, every right side modulo 3 is attained since \(u+v,u-v\) are independent coordinates. The two partial derivatives cannot both vanish mod 3 (their sum is \(-2s\)); hence every such target lifts. This is the noncube branch.

Otherwise \(R\equiv1\bmod9\), and \(T^3=R\) has a unique solution \(T\equiv1\bmod3\): write \(T=1+3w\) and use \(T^3=1+9(w+3w^2+3w^3)\) with unit derivative in the parenthesis. This \(T\) is itself a unit square. Divide all three squared legs by \(T\), reducing to product 1. Write \(D=N/T-3\); the last formula now has \(s=0\). Necessarily \(9\mid D\), and \(D/9\bmod3\) is a square. Its unit value 1 is always attained: take \(y=1,\ x=1+3u\), so \(D/9=u^2/(1+3u)\), which lifts a unit square root.

If \(3\mid D/9\), then \(u=v\bmod3\). Write their common residue \(r\in\{0,1,2\}\). The quadratic term \(u^2+uv+v^2=(u-v)^2+3uv\) and the cubic term show
\[
                          D/27\equiv r^2(1+2r)\bmod3.
\]
This takes the values 0, 0, 2, and never 1. Conversely take \(x=y=1+3u\); then
\[
                     D/27=\frac{u^2(1+2u)}{(1+3u)^2}.
\]
Its derivative mod 3 is \(2u\), which is a unit at \(u=1,2\). These two roots give every target \(D/27\equiv0,2\), respectively. In particular, the deep range \(81\mid D\) is all attainable: the \(u\equiv1\) branch is not itself the all-equal point. Finally
\[
      \Delta=T^3D(27+9D+D^2),
\]
and if \(9\mid D\) the second factor in parentheses has valuation 3 and leading unit 1. This translates the three ranges for \(D\) to the discriminant table. Also \(3T\equiv3\bmod9\), justifying the initial norm congruence.

## Actual 3-adic distinctness and control

For \(P\ne0\), the constructions above give a point not all equal in its squared coordinates. In the unit-cube branch with \(y=1\) the value of \(D/9\) is a unit, so \(x\ne1\). In the two deep branches \(x=y\) but \(x\ne z\), since otherwise \(x^3=1\) in \(1+3\mathbb Z_3\) and \(x=1\), contrary to \(u\) being a unit. In the noncube branch equality would give a cube root of \(R\), impossible. With mixed valuations inequality of some squares is automatic. At any such point the norm gradient on the product torus is nonzero over \(\mathbb Q_3\): in the two-coordinate chart its components are \(1-z/x,1-z/y\). The \(3\)-adic implicit function theorem gives infinitely many nearby integral signed solutions (unit-square conditions are open at nonzero legs). Any locus with two equal squares has only finitely many points, since a repeated square \(x\) obeys \(x^2(N-2x)=P^2\). So a solution with all squares distinct exists, even if forced to have repeated residues mod 3.

The [exact replay](../../04-computation/experiments/pollock_triadic_norm_product_locus_20261210.js) checks all unit product and norm pairs modulo 81, comparing the criterion with the direct square-coordinate image. The hard distinction at this prime is not a parity-of-valuation rule alone: at intermediate discriminant valuations the leading unit matters, whereas all deeper unit-cube cases lift.
