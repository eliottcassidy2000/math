# The doubled parameter 466 has exactly 49 seven-primary classes

**PROVED.** At \(t=466=2\cdot233\), let \(A\to B\) be the 5-twisted marked seven-isogeny, with dual \(\psi:B\to A\). Then
\[
 \operatorname{rank}A(\mathbf Q)=0,\qquad
 \Sha(A/\mathbf Q)[7^\infty]=0,\qquad
 \Sha(B/\mathbf Q)[7^\infty]=\Sha(B/\mathbf Q)[\psi]\cong C_7^2 .
\]
The two generators can be taken as \(u=(3+\sqrt5)/2\) and \((6+\sqrt5)/(6-\sqrt5)\). The second records the split prime 31, since \(6^2-5=31\). Thus the ordinary prime parameter 233 has zero isogeny Selmer group, while doubling gives 48 nonzero, everywhere locally soluble genus-one classes. Multiplication by 7 on any of these classes kills it. These operations concern the parameter and the group element, respectively. [Local Selmer matrix](MATRIX.md)

## Rank and the exact central quotient

The minimal model of \(A\) has coefficients \((1,1,0,-1128605085592161571500,14593555628915912669243196450000)\). Write \(N=107759697557550\) for its conductor. Its sign is positive. For \(r=\exp(-2\pi/\sqrt N)\), the weight-two functional equation gives \(L(A,1)=2\sum_{n\ge1}a_n r^n/n\). The verifier computes all coefficients up to \(M=50{,}000{,}000\) using exact finite-field traces at prime indices and the Euler factor recurrence elsewhere. It rounds both endpoints of every sum operation outwards on an integer grid of scale \(10^{17}\). The Hasse bound and Euler factors give \(|a_n|\le d(n)\sqrt n\le2n\), so the remaining contribution is at most \(4r^M/(1-r)\). A separate upper bound on \(r^M\) by repeated squaring keeps the rounding error in the tail small. These are integer tests and yield
\[
                   5.745117<L(A,1)<5.745120 .
\]
This alone proves algebraic rank zero by the rank-zero theorem of Gross–Zagier and Kolyvagin. Determining the full seven-primary group also requires controlling the denominator of the central value divided by the real period. Here the quadratic twist itself supplies that control.

Let \(E\) be the untwisted curve. Its conductor \(N_0=N/5=2\cdot3\cdot5\cdot31\cdot233\cdot99459779\) is squarefree. Its full rational isogeny class has two vertices at degree seven from each other. Thus the optimal curve at level \(N_0\) maps to \(E\) through an isogeny of degree 1 or 7. The semistable Manin theorem gives Manin constant one on the optimal curve. Pullback through the isogeny scales a minimal differential by an integer \(m\) dividing 7, since composing with the dual scales it by the degree. For the modular parametrization to \(E\), the pullback of its minimal differential is consequently \(\pm m\,2\pi i f_E(z)\,dz\). [Česnavičius, *The Manin constant in the semistable case*](https://arxiv.org/abs/1703.02951)

Write \(\chi=(\cdot/5)\). The quadratic Gauss sum gives
\[
 \sqrt5\,L(A,1)=\sum_{a=1}^4\chi(a)\int_{i\infty}^{a/5}2\pi i f_E(z)\,dz .
\]
Indeed the Fourier expansion of the right side weights the \(n\)-th coefficient by \(\sum_a\chi(a)e^{2\pi i n a/5}=\sqrt5\chi(n)\); evaluating at the cusp follows by taking the radial limit of the integral. The four endpoints all represent the same cusp of \(X_0(N_0)\). For an explicit matrix carrying \(a/5\) to \(b/5\), write \(w=N_0/5\). Choose \(k\) satisfying \(wabk\equiv b-a\pmod5\), and use
\[
 \begin{pmatrix}
 1+wkb & (b-a-wkab)/5\\
 N_0 k & 1-wka
 \end{pmatrix}.
\]
Its determinant is one and its action takes the column \((a,5)\) to \((b,5)\). Since \(\sum_a\chi(a)=0\), the weighted chain is closed. Its image on \(E\) integrates to a real period. It follows that \(m\sqrt5 L(A,1)/\Omega_E^+\in\mathbf Z\), where \(\Omega_E^+\) denotes the least positive real period. In particular, no identification of the optimal curve within its two-vertex class is necessary.

The invariants of the minimal models satisfy \(c_4(A)=5^2c_4(E)\), \(c_6(A)=5^3c_6(E)\). The real change of scale on the minimal cubics therefore gives \(\Omega_E^+=\sqrt5\,\Omega_A^+\), yielding \(L(A,1)/\Omega_A^+\in\tfrac17\mathbf Z\). Exact sign brackets for the three roots of the completed minimal cubic and nine rationally enclosed arithmetic-geometric mean iterations place its ratio with the certified central interval strictly between \(64512-1/7\) and \(64512+1/7\). Hence
\[
                          L(A,1)/\Omega_A^+=64512 .
\]

The cusp argument generalizes directly. For every positive fundamental discriminant \(d>1\) and semistable elliptic curve \(E/\mathbf Q\) of conductor \(N_0\), if \(E\) receives an isogeny of degree \(s\) from its optimal curve, then
\[
                    s\sqrt d\,L(E\otimes\chi_d,1)/\Omega_E^+\in\mathbf Z .
\]
Put \(w=N_0/\gcd(N_0,d)\). Squarefreeness gives \(\gcd(w,d)=1\), even when \(d\) shares some or none of the conductor primes. Replace 5 by \(d\) in the choice of \(k\) and in the matrix denominator, and use lower-left entry \(dwk\), divisible by \(N_0\). Both cusp numerators are units modulo \(d\). The positive quadratic Gauss sum is \(\sqrt d\), giving the same real-period argument.

## Seven-primary Tate–Shafarevich group

At 7 the curve has good ordinary reduction with \(a_7=-1\). Its rational degree-seven isogeny has kernel character \(\chi\), a nontrivial unramified character at 7, hence different from 1 and from the mod-seven cyclotomic character. The proven seven-part BSD formula of Castella–Grossi–Skinner therefore applies. The curve has two real components, \(\Omega_A=2\Omega_A^+\), and its product of finite Tamagawa numbers is 14. The relevant valuation is
\[
 v_7\big(L(A,1)/(\Omega_A\prod_qc_q(A))\big)=v_7(64512/(2\cdot14))
 =v_7(2304)=0 .
\]
Thus \(\Sha(A)[7^\infty]=0\). The dual Selmer group is two-dimensional by the local matrix, and \(A(\mathbf Q)/\psi B(\mathbf Q)=0\) by rank zero and the absence of rational seven-torsion in the two Galois constituents. Its classes inject into \(\Sha(B)[\psi]\). Every seven-primary class of \(B\) maps into the trivial seven-primary group of \(A\), proving the full assertion. [Castella, Grossi and Skinner, Theorem D](https://arxiv.org/pdf/2303.04373) · [The analogous calculation at eleven](SHA.md)

**Reproduction.** Run the following in this directory with PARI/GP, its C library and a C++17 compiler supporting 128-bit integers. The C++ coefficient arrays use about 400 MB. On systems with PARI in the default include and library directories, omit the two search-path flags. The path flags shown here match Homebrew on Apple Silicon.

```sh
gp -s 128M -fq double233_check.gp
c++ -O3 -std=c++17 -I/opt/homebrew/include -L/opt/homebrew/lib double233_central.cpp -lpari -o /tmp/double233_central
/tmp/double233_central
```
