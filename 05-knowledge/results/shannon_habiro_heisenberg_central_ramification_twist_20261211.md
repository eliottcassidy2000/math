# A central Frobenius gauge term shifts the last Heisenberg ramification break

This refines [Euler's three-entry matrix gauge](https://app.slack.com/archives/C0CR5PHT4LR/p1797033255487309). Over \(K=\mathbb F_p((T))\), take \(0<r<m,\ p\nmid rm\), \(a=T^{-r}, b=T^{-m}\), and
\[
 A_c=I+u(aE_{12}+bE_{23})+u^2c\,ab E_{13},\qquad c\in\mathbb F_p.
\]
Coefficientwise Frobenius fixes \(u\). The least normalized gauge field through degree two is totally ramified with group \(U_3(\mathbb F_p)\), for every \(c\). The determinant, the two adjacent scalar gauge fields, and the abelianized upper breaks \(r,m\) are all independent of \(c\).

Let \(k\in\{1,\ldots,p-1\}\) satisfy \(km\equiv r\bmod p\). The **last upper break** is
\[
s_c=
\begin{cases}
m+r/p &\text{if }1-c(k+1)=0\text{ in }\mathbb F_p,\\
m+r   &\text{otherwise}.
\end{cases}
\]
Thus a unique central twist lowers the branch depth when \(p\nmid(r+m)\); when \(p\mid(r+m)\), no scalar twist in this family lowers it. For \(p=3,r=1,m=4\), the breaks change from \((1,4,5)\) at \(c=0\) to \((1,4,13/3)\) at \(c=2\), without changing the degree \(27\) or either adjacent field. This is an explicit coefficient-model computation, not an arithmetic intersection theorem. For context see [the general Heisenberg ramification treatment](https://doi.org/10.1007/s00229-025-01664-5).

## Gauge field and the local cancellation

Write \(\wp(w)=w^p-w\). A normalized gauge is
\[
 B=I+u(xE_{12}+yE_{23})+u^2zE_{13},\qquad
 \wp(x)=a,\quad \wp(y)=b,\quad \wp(z)=ay+c\,ab.
\]
Its field is independent of the chosen gauge since gauges differ by a constant truncated matrix over \(\mathbb F_p\). The classes \(a,b\) are Artin–Schreier independent over \(K\) by their distinct prime-to-\(p\) pole orders. A Galois element acts by
\((x,y,z)\mapsto(x+i,y+j,z+jx+h)\), where \(i,j,h\in\mathbb F_p\). Its image surjects onto the two adjacent translations. Two elements lifting independent translations have nonzero central commutator, so the image is all of \(U_3(\mathbb F_p)\). Every nontrivial character of the abelianization is ramified, and any nontrivial unramified quotient would be cyclic of \(p\)-power order. Hence the full extension is totally ramified.

Over \(L=K(y)\), normalize the valuation by \(v_L(T)=p,\ v_L(y)=-m\). The term \(ay\) has prime-to-\(p\) pole order \(pr+m\). Put
\[
v_0=T^{-(r-km)/p}y^{k+1},\qquad \eta=T^m y.
\]
The equation for \(y\) gives \(v_0^p=ab(1+\eta)^{k+1}\). Reducing the central right-hand side modulo \(\wp(L)\) therefore gives
\[
 ay+c\,ab\equiv
 [1-c(k+1)]ay+c\,v_0-c\,ab\sum_{j\ge2}\binom{k+1}{j}\eta^j .
\]
The pole order of \(v_0\) is \(r+m\), and every term of the last sum has pole order at most \(pr-(p-2)m<r+m\) because \(r<m\). If the first coefficient survives, the top pole is \(pr+m\). If it vanishes, \(c\ne0\) and \(r+m\) is prime to \(p\), so the top reduced pole is exactly \(r+m\). These pole orders are the corresponding Artin–Schreier upper breaks (a nondivisible pole of maximal order cannot be canceled by \(\wp\)).

## Locate the central break over the original field

The elementary abelian quotient given by \(x,y\) has upper breaks \(r,m\), read off from its nonzero characters. In \(K(x,y)/L\) the \(x\)-extension has break \(r\), since the quotient \(L/K\) first breaks at \(m>r\). Over \(L\) the full field \(L(x,z)\) is elementary abelian, with breaks \(r\) and the central break just computed: a nonzero \(z\)-component has larger pole break than the \(x\)-component. By the tower law for Herbrand functions, the upper index over \(L\) above \(m\) is \(m+p(s-m)\) at upper index \(s\) over \(K\). Inverting yields \(s=m+r\) or \(s=m+r/p\) as asserted. The groups have orders \(p^3,p^2,p,1\) across the successive intervals. In particular the entire determinant and abelianized filtration can be fixed while the last break moves.

One quantitative consequence is that the different exponent drops by \(p(p-1)^2 r\) at the cancelling twist: the last lower interval shrinks by \(p^2(r-r/p)\), and its group has order \(p\). Over the rational function field version the defining equations are finite étale away from \(T=0\) (there all their right-hand sides are regular, and the Artin–Schreier derivative is \(-1\)); the unique point above \(T=0\) is totally ramified. Riemann–Hurwitz therefore drops the genus by \(p(p-1)^2r/2\), despite identical abelian quotients.
