# Complementary divisors cancel the top three carry coefficients

**PROVED.** Put \(n\ge3,\ k=2^n,\ P=2^k+1\). Every complementary pair \(de=P,\ 1<d,e<P\) gives a nonconstant Boolean function
\[
         Z_{d,e}(r)=[d\mid r]+[e\mid r]\qquad(1\le r<P)
\]
invariant under doubling, tripling, and the translated Collatz step \(3/4\). No coprimality of \(d,e\) is required. Its algebraic degree in the \(k\) bits of \(x=r-1\) satisfies
\[
                             \deg Z_{d,e}\le k-4.
\]
The bound is sharp at \(F_5\) by the [degree-28 certificate](fermat-marked-subtrace.md#degree-28-is-possible-only-away-from-the-marked-test). The cancellation comes from an exact reciprocity for counts of sign changes under doubling.

More generally the space of binary functions fixed by **every orientation** of the [additive Fourier transform](fermat-carry-fourier-degree.md) has dimension \(\tau(P)/2\), where \(\tau\) here counts positive divisors. Its basis consists of the constant and these complementary pairs, one per unordered pair. Every function in this space has degree at most \(k-4\), and **none** can detect the [odd marks](fermat-marked-cycles.md). It is essential to retain a choice of orientation in the [Fourier-fixed witness theorem](fermat-fourier-toggle.md).

## The exact reciprocity

For an odd \(p>1\), let \(N_p(a)\) count the integers \(1\le v\le(p-1)/2\) with \(2^av\bmod p>p/2\). Whenever \(d,e\) are odd and \(de\equiv1\bmod 2^{a+1}\), for \(a\ge1\) we have
\[
               \boxed{\ N_d(a)-N_e(a)=(d-e)/4.\ }               \tag{1}
\]
In particular for a complementary pair at \(P\) this holds simultaneously for \(1\le a\le k-1\).

For even \(m\) and odd \(p\) coprime to \(m\), write
\[
                    F_m(p)=\sum_{i=1}^{m/2}\lfloor pi/m\rfloor .
\]
If \(de\equiv1\bmod m\), then
\[
                F_m(d)-F_m(e)=(d-e)(m+2)/8.                  \tag{2}
\]
It suffices to show that the sum of fractional parts over this half interval is invariant under inversion of the multiplier. The endpoint has fractional part \(1/2\). Put \(B(t)=\{t\}-1/2\) at nonintegers, zero at integers, and define
\[
 L_m(p)=\sum_{i\bmod m} B(i/m)B(pi/m).
\]
Changing variables shows \(L_m(d)=L_m(e)\). The function \(B(2t)-2B(t)\) equals \(1/2\) on \(0<t<1/2\), equals \(-1/2\) on \(1/2<t<1\), and vanishes at the endpoints and midpoint. By oddness,
\[
 \begin{aligned}
 \sum_{i=1}^{m/2-1} B(pi/m)
   &=\sum_{i\bmod m} \big(B(2i/m)-2B(i/m)\big)B(pi/m)\\
   &=L_{m/2}(p)-2L_m(p).
 \end{aligned}
\]
In the last step pair \(i,i+m/2\) and use \(B(t)+B(t+1/2)=B(2t)\). This proves the asserted invariance, and summing \(pi/m\) gives (2).

Now set \(L=2^a\). The half interval splits at multiples of \(p/(2L)\). The upper-half test selects alternate intervals, giving
\[
 N_p(a)=\sum_{i=1}^{L}(-1)^i\lfloor ip/(2L)\rfloor
         =2F_L(p)-F_{2L}(p).
\]
Applying (2) at both scales proves (1).

## How a sign count becomes a Boolean coefficient

Every prime divisor of \(P\) is \(1\bmod 4k\) by the order of \(J=1+2^{k/2}\). Thus all divisors \(p\) of \(P\) are \(1\bmod16\). Multiplication by \(2^a\) on the half interval \(1,\ldots,(p-1)/2\) is a permutation after folding each residue to its positive absolute representative modulo \(p\). Keep the sign bit \(\sigma_a(v)\) before folding. On composition these bits add by XOR, with the second input permuted. Hence
\[
 \sum_v\sigma_a(v)=N_p(a)\equiv a N_p(1)=a(p-1)/4=0\bmod2.
\]
For \(0<a<b<k\), exactly \(N_p(b-a)\) of the two bits \(\sigma_a(v),\sigma_b(v)\) disagree by the same permutation law.

The coefficient of the monomial omitting bits in \(I\) is the parity of selected inputs with zeros at all sites in \(I\). For the indicator \([P/p\mid r]\), those inputs are \(x=(P/p)v-1\) for \(1\le v<p\). Their bits from the most significant onward are exactly the first \(k\) fractional binary digits of \(v/p\), since \(\lfloor 2^k v/p\rfloor=(P/p)v-1\). Requiring a zero at the first bit restricts \(v\) to the half interval. The bits at offsets \(a,b\) are then precisely \(\sigma_a(v),\sigma_b(v)\).

The counts with zero omitted bits and with one are \(p-1,(p-1)/2\). For two including the first, the count is \((p-1)/2-N_p(a)\). All are even. Taking the first bit as one of the omissions at each stage loses nothing. Once higher coefficients vanish, signed rotation acts as pure rotation on the current highest degree, since the complemented seam only introduces lower terms. With three omissions the count is
\[
             (p-1)/2-\big(N_p(a)+N_p(b)+N_p(b-a)\big)/2 .      \tag{3}
\]
Indeed the count of the union of two sets is half the sum of the two sizes and the size of their symmetric difference.

By (1) and \(d,e\equiv1\bmod16\), the counts \(N_d(c),N_e(c)\) agree modulo four for each required offset. Thus (3) has the **same parity** for the two indicators. All degree-\((k-3)\) coefficients cancel, proving the degree bound. This argument is independent of the number of distinct prime factors.

## Why the orientation must survive

Extend each function by zero at \(r=0\). At any primitive \(P\)-th root \(\zeta\) in characteristic two put \(\widehat f(a)=\sum_r f(r)\zeta^{ar}\). If a function equals its transform for every orientation, changing \(\zeta\) to \(\zeta^u\) for a unit \(u\) shows \(f(ua)=f(a)\). These unit orbits are exactly the classes of equal gcd with \(P\), by reduction to each prime power. The functions \(Z_d=[d\mid r]\) for proper divisors \(d\mid P\), including 1, are a basis on nonzero inputs by triangular evaluation at the proper divisors themselves.

For \(a\ne0\), the geometric sum over nonzero multiples of \(d\) gives
\[
                        \widehat Z_d(a)=1+Z_{P/d}(a).
\]
The zero-frequency value vanishes by even cardinality. Here \(Z_P=0\), so \(Z_1\) is fixed. All other coefficients of a common fixed function must agree under \(d\leftrightarrow P/d\). There is no central divisor because \(P\) lies strictly between squares. Equal coefficients on each pair also cancel the extra constants, proving sufficiency and the dimension formula. Since every mark is a unit, the nonconstant basis elements vanish on all marks. The constant has even pairing as well.

This explains a boundary at the two thirteens. A common fixed function other than a constant exists exactly when \(P\) is composite. Even then, imposing all orientations erases the distinction needed for the odd marked cycle. The [single-orientation calculation](fermat-thirteen-fourier.md) avoids this obstruction.

## Exact checks

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/fermat_complementary_coefficients.py`. The [checker](../04-computation/experiments/fermat_complementary_coefficients.py) checks (1) by direct half-interval counts for one representative of every odd residue at each modulus \(2^{a+1}\), \(1\le a\le11\), paired with its inverse. This gives 4,094 pairs. It also tests the [compressed coefficient calculation](fermat-affine-mark-face.md) on all 16 and 2,048 rotation classes at \(F_3,F_4\), giving ranks 3 and 7 before imposing time invariance.
