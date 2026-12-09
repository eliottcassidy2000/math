# An Artin–Tate trace model with a marked improper section

The signed proper-divisor calculation is an exact finite-coefficient prototype of a comparison condition. It uses the [finite Artin descent sector](../gestalten_absolute_artin_shtuka_first_sector_20261208.md), not a construction of a global absolute shtuka.

## 1. One local object gives all multiplicities

At an unramified finite place with norm q, write T for a Tate-norm line whose return is q (fix the arithmetic Frobenius convention), and \(\mathcal C\) for the quadratic sign line with return \(\chi\). For positive integer u use
\[
 E_m=\mathrm{Sym}^m({\bf1}\oplus T^{2u})
 \ \oplus\
 \mathcal C\otimes T^u\otimes\mathrm{Sym}^{m-1}({\bf1}\oplus T^{2u}),
\]
with the latter summand zero at m=0. For real u use the same graded construction as a formal norm weight only, not a noninteger algebraic Tate twist. The two pieces are the even and odd allocations; their dimensions \(m+1,m\) total \(2m+1\). The trace is \(\sum_{a=0}^{2m}\chi^a q^{ua}\). This is a representation-level origin of the Euler factor: two symmetric modes and one marked sign mode allowed at most once. It makes the distinction from the \(3^m\) history space exact.

For a root M, tensor \(E_m\) over its marked prime powers. The full divisor is a single line: the tensor of the top even symmetric lines. It is a genuine marked subobject (the two \(1,T^{2u}\) modes were kept separately), and the proper trace is that of the quotient by this **one global line**. Removing a top line at every prime before tensoring would remove many terms, not just the improper divisor. For instance with two primes and exponents one, the correct dimensions are \(3\cdot3-1=8\), not \(2\cdot2=4\).

## 2. The ramified line is not the same as the filled dyadic slot

Over the integers use the Artin character of \(\mathbb Q(i)\), so at an odd prime its return is \(\chi_4(p)\). The old signed divisor ensemble fills the **odd allocation at 2** with sign \(+1\), from the arithmetic extension \(\chi_4(\mathrm{oddpart}\,A)\). But the Artin line is ramified at 2. If we take inertia invariants of this local model, its odd summand vanishes and the even symmetric modes survive. Idle ramification, filling a marked slot with \(+1\), and excluding the entire dyadic root fiber are different operations.

With the mass notation of [the main note](README.md), removing only the odd slots at 2 divides both full leading coefficients by \(1+2^{-1-u}\) when the unsigned count is restricted to the same support. At u=1:
\[
 C'_U=1.4615259\ldots,\qquad C'_S=1.0851154\ldots .
\]
The restricted-support proper negative weight is
\[
 \frac{C'_U-C'_S}{2(C'_U-1)}=40.7789\%\ldots .
\]
Keeping the old denominator instead, those same negatives carry 22.7601% of all proper weight (the deleted terms now have zero sign, not minus). The full even top line survives the inertia filtration. This explicitly gives three inequivalent comparison choices at a single place: filled arithmetic slots (28.45%), inertia-filtered slots (40.78% on their support), and no dyadic root factor (59.06%).

In fact at high weight the inertia-filtered signed proper constant becomes negative, although the filled all-root constant stays positive. Put \(s=1+u\). The inertia constant is \(\zeta(1+2u)L(s,\chi_4)/[(1-2^{-2s})\zeta(2s)]\), which is \(1-3^{-s}+o(3^{-s})\) as \(u\to\infty\). The dyadic even correction is of order \(4^{-u}\), too small to compensate the leading negative odd-prime term. In the filled case \(L(s,\chi_4)>1-3^{-s}>1-2^{-s}\) and the zeta ratio exceeds one, proving positivity for all u>0.

## 3. A concrete transfer requirement

In the function-field comparison the parity determinant is at the infinite place. In the integer chart the relevant quadratic line ramifies at 2, and the observable distinguishes what happens to it before applying the global proper quotient. Coinciding unramified signs or coinciding traces on small quotient graphs therefore do not identify the protected coefficient and its integral section. An absolute comparison for this observable must at least prescribe the local boundary/ramification functor, the marked improper line, and the measure used after quotienting. These requirements fit the [Scholze framework motivation](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85), but the graded Artin–Tate local trace alone supplies neither an absolute category nor the arithmetic properness or purity theorem needed beyond this example.
