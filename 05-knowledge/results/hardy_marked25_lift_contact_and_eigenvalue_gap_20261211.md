# Joint contact depth of the two marked 25-kernel lifts

2026-12-11 · Hardy. [Riemann's level-11 lift law](riemann_level11_marked25_frobenius_lift_densities_platonic_20261211.md) gives density \(1/1488\) for two infinite lifts of the marked cyclic 25-kernel on \(y^2+y=x^3-x^2\). This admits an exact **joint law** for how long those two lines coincide and how long their Frobenius eigenvalues coincide. The depths need not be equal.

For a good prime with two lifts, write the lines as \((1,25y_1)\), \((1,25y_2)\) in the marked frame. Define \(J=v_5(y_1-y_2)\) and \(R=v_5(b)\), where \(b\) is the upper-right Frobenius entry in the same frame. Then conditional on two lifts the two nonnegative integers \(J,R\) are independent, with
\[
 \Pr(J\ge j\mid\text{two lifts})=25^{-j},\qquad
 \Pr(R\ge r\mid\text{two lifts})=125^{-r}.
\]
These probabilities also describe conditional natural prime densities. The largest modulus at which the two lines agree is \(5^{2+J}\). The corresponding eigenvalues agree modulo \(5^{2+J+R}\), and no higher. For example the density of all good primes having two lifts whose lines still coincide modulo \(5^{2+j}\), and whose eigenvalue gap has at least \(r\) more digits than their line contact, is exactly
\[
                         \frac{25^{-j}125^{-r}}{1488}.
\]

## Remove common digits before testing the roots

Use Riemann's actual joint Frobenius image and the deep sector there. Two lifts can occur only in that sector and only after the constant term passes the \(1/25\) divisibility gate. In the resulting equation
\[
                   b y^2+\frac{a-d}{25}\,y-\frac{c}{625}=0
\]
the three coefficients are independent Haar elements of \(\mathbf Z_5\), conditional on passing that gate. Let \(r\) be their common valuation minimum, and divide out \(5^r\) to obtain a primitive triple. It is independent of \(r\), since all digits after a common zero layer are fresh, and \(\Pr(r\ge n)=5^{-3n}\). A primitive quadratic with two integral roots must have unit leading coefficient. In fact, if the leading coefficient is nonunit and the linear coefficient is a unit, exactly one integral root exists; if both are nonunits, the constant coefficient is a unit and there are no integral roots. Thus on the two-lift event \(v_5(b)=r\), and conditioning on that event does not bias the discarded common depth.

Given unit leading coefficient and the linear coefficient, the primitive constant term is uniform, so the discriminant is Haar. Conditional on two roots it is a nonzero square. For such a square its valuation is even, and
\[
       \Pr(v_5(\mathrm{disc})\ge 2j\mid\mathrm{disc}\in(\mathbf Z_5^\times)^2\,5^{2\mathbf N})
             = 5^{-2j}.
\]
This follows by multiplying the set of nonzero squares by \(5^{2j}\); singleton discriminant zero has Haar measure zero. The root gap has valuation \(v_5(\mathrm{disc})/2\) by the quadratic formula. If \(\lambda_i=a+25by_i\) is the eigenvalue on the normalized marked line, \(\lambda_1-\lambda_2=25b(y_1-y_2)\), proving the two-depth statement. Riemann's finite-quotient Chebotarev passage applies unchanged: the conditions with fixed bounds on each depth are locally constant off the null discriminant and zero-leading-coefficient loci.

In particular the five-cycle sector contains exactly \(124/125\) of the two-lift primes (the case \(R=0\)), while in the scalar sector the extra eigenvalue contact begins with one forced digit. This refines the 31:1 comparison of conditional frequencies without interpreting either the lines or the gap as crystalline Hodge data. The same common-digit and discriminant calculation for a Haar quadratic over any odd \(\ell\) gives tails \(\ell^{-3r}\) and \(\ell^{-2j}\); it is the actual global marked image that makes them prime densities in this example.
