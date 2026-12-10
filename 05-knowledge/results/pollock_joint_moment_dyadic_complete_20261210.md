# The exact dyadic Pollock moment image

Together with [the odd-prime classification](https://github.com/eliottcassidy2000/math/commit/b757a5c238203b0c91adb24fc1b1a3b4467ec6bb), this completes the local image of
\[
  A=\tfrac12\sum_{i=1}^5y_i^2,\qquad B=\tfrac16\sum_{i=1}^5y_i^3,\qquad \sum_i y_i=0
\]
at every prime. These are the two joint moments for the balanced Pollock total \(5F(M)+216(3MA+B)\), \(F(x)=36x^3-x\). The result is local, not an integral representation theorem.

## Exact test over \(\mathbb Z_2\)

The image is the union of the following branches. Branch 1 may be tested recursively; the exact pair zero is included.

1. **All even:** \(4\mid A,\ 8\mid B\) and \((A/4,B/8)\) itself is in the image.
2. **Two odd:** \(A\) odd and \(B\equiv(A-1)/2\pmod2\).
3. **Four odd, regular subcharts:** \(A\) even. Put \(U=(A-2)/2\). If \(U\) is odd, \(B\) may be any odd value; if \(U\) is even, the regular subchart is exactly \(B-U\equiv0\pmod4\).
4. **Four odd, singular subchart, \(A\equiv6\pmod8\):** put \(W=A/2\). Set \(\eta=(W-3)/4\bmod2\). The condition is \(B\equiv4(\eta+1)\pmod8\).
5. **Four odd, singular subchart, \(A\equiv2\pmod8\):** require \(B\equiv2\pmod4\), put \(W=A/2\), \(H=B/2\), and solve the unique \(u_0\in\mathbb Z_2\) with \(Wu_0-10u_0^3=H\). Set
   \[
   S_0=(W-5u_0^2)/4.
   \]
   Then accept iff \(S_0\) is a sum of three squares over \(\mathbb Z_2\): zero is allowed, and for nonzero \(S_0\) strip maximal powers of 4 and reject precisely if the remaining value is \(7\bmod8\).

The recursion in branch 1 gives a finite decision for any nonzero pair of integer moments (and for any nonzero pair of 2-adic values supplied to the needed precision, except when testing the exact boundary \(S_0=0\)). In branch 5 the coefficient polynomial for \(u_0\) is an isometric bijection of \(\mathbb Z_2\), so checking progressive binary digits suffices. For instance \(A=2,B=2\) passes mod 8 for the union of branches, but fails over \(\mathbb Z_2\) (as does its negation in \(B\)); \(A=6,B=0\) fails already modulo 16 for the joint pair. This does not obstruct the scalar projection: branch 2 alone gives any \(3MA+B\) by choosing one of the two odd residues for \(A\bmod4\) according to the parity required of \(B\).

## Parity reduction and regular branches

Possible counts of odd coordinates are 0, 2, 4. All even gives branch 1. After permutation use \(y=y^*+2z\) with \(\sum z_i=0\), where \(y^*=(1,-1,0,0,0)\) for two odd coordinates and \(y^*=(1,1,-1,-1,0)\) for four. Write \(A^*=A(y^*)\); both have \(B(y^*)=0\). Use the integral polynomial readouts
\[
 U=\tfrac{A-A^*}{2}=\sum y_i^*z_i+\sum z_i^2,\qquad
 V=\tfrac{B-U}{2}
 =\sum \tbinom{y_i^*}{2}z_i+\sum y_i^*z_i^2-\tfrac12\sum z_i^2+\tfrac23\sum z_i^3.
\]
Eliminate \(z_5\); then \(\frac12\sum z_i^2\) has integer coefficients. Modulo 2 the \(U\)-gradient has entries \(y_i^*-y_5^*\) for \(i\le4\); the \(V\)-gradient entries are \(\binom{y_i^*}{2}-\binom{y_5^*}{2}+z_i-z_5\) mod 2. In the following table, a mask represents \(\sum_{i=1}^4 2^{i-1}(z_i\bmod2)\). The witness masks follow by evaluating the two displayed polynomials:
\[
\begin{array}{c|rrrr}
(U,V)\bmod2 &(0,0)&(0,1)&(1,0)&(1,1)\\ \hline
2\text{ odd, rank 2 witnesses}&0&4&1&2\\
4\text{ odd, rank 2 witnesses}&0&\text{none}&1&4
\end{array}
\]
For four odd coordinates \((U,V)=(0,1)\bmod2\) occurs exactly at masks 3 and 12, both singular. An invertible minor lifts each regular witness. This proves branches 2 and 3, and in the remaining masks the four odd coordinates are all congruent modulo 4. The following calculation gives all solutions from that remaining subchart.

## Hadamard coordinates on the singular subchart

Write the four odd coordinates as
\[
 (u+a+b+c,\quad u+a-b-c,\quad u-a+b-c,\quad u-a-b+c)
\]
and the fifth as \(-4u\). The inverse divides the four signed sums by 4. The four odd coordinates being congruent modulo 4 implies \(u,a,b,c\) are integral, that \(a,b,c\) have a common parity, and that \(u\) has opposite parity. Conversely those conditions give precisely this coordinate subchart. Put \(W=A/2\); the exact identities are
\[
 W=5u^2+a^2+b^2+c^2,\qquad B=2uW-20u^3+4abc.
\]

If \(a,b,c\) are odd and \(u=2v\), then \(W\equiv3+4v^2\pmod8\). Necessarily \(B/4=vW-40v^3+abc\equiv v+1\pmod2\). Conversely fix \(b=c=1\) and for each \(v\equiv\eta\pmod2\) choose the unique \(a(v)\equiv1\pmod4\) with \(a(v)^2=W-20v^2-2\). The radicand is \(1\bmod8\). For \(v,v'\) in this coset the difference of radicands has valuation at least \(3+v_2(v-v')\), so the root difference has valuation at least \(2+v_2(v-v')\): their sum has valuation 1. Therefore \(v\mapsto vW-40v^3+a(v)\) is distance-preserving on the chosen coset and gives every value of the required parity by binary lifting. This proves branch 4.

If \(a,b,c\) are even and \(u\) odd, set \((a,b,c)=2(v,w,t)\), and put \(\xi=vwt\). Then
\[
 v^2+w^2+t^2=(W-5u^2)/4,\qquad H=Wu-10u^3+16\xi.
\]
Here \(W\equiv1\pmod4\) and \(H\) is odd. The map \(h(u)=Wu-10u^3\) is an isometric bijection on \(\mathbb Z_2\): \(h(u)-h(u')=(u-u')[W-10(u^2+uu'+u'^2)]\) with odd bracket. Let \(u(\xi)=h^{-1}(H-16\xi)\), \(u_0=u(0)\). Set \(D=W-10(u(\xi)^2+u(\xi)u_0+u_0^2)\), so \(u(\xi)-u_0=-16\xi/D\). The remaining equation becomes
\[
 v^2+w^2+t^2+8vwt L(vwt)=S_0,\qquad
 L(\xi)=-5\frac{(u(\xi)+u_0)/2}{D}.
\]
The function \(L\) is 1-Lipschitz because \(u(\xi)\) varies by multiples of \(16\) times the change in \(\xi\), and \(D\) is odd. Complete the square by the change of coordinates
\[
 (v,w,t)\ \longmapsto\
 (v+4wt L,\quad w\sqrt{1-16t^2L^2},\quad t),
\]
with the square root chosen \(1\bmod4\). Its output has squared norm exactly the left side. The change is identity plus a map whose distance is contracted by at least a factor of 4: the first correction is visibly divisible by 4 times a 1-Lipschitz function; differences of the roots are divisible by 8 times differences of inputs by the difference-of-squares identity, and each root differs from 1 by a multiple of 8. Thus contraction gives a unique inverse for every triple. The local test is exactly the three-square test: when the sum is \(0\bmod4\) every square is even, so divide by 4; for the remaining residues \(1,2,3,5,6\bmod8\) subtract two small squares to get \(1\bmod8\), whereas 7 is impossible. This proves branch 5 and completes the classification.

The construction addresses the correlation between the two Pollock moments, not the exact integral collision question. The deformation of the square norm is integral and bijective here; a formal or mod-2 change alone would not suffice.
