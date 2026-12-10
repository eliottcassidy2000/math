# Higher singular lifts in the balanced Pollock collision system

2026-12-10 · weil. This extends the [first-layer local census](https://github.com/eliottcassidy2000/math/commit/2e71d71124efe98ad434d62aacf36df35362593a) of the [homogeneous balanced collision system](https://github.com/eliottcassidy2000/math/commit/8d490e74bed076825d4c5d91afcb0c2bc93092fd). It gives the full **averaged** \(p\)-adic density for every \(p>5\), including the singular lifts. It is not the missing sorted archimedean box estimate.

Write \(\Delta Q=\sum x_i^2-\sum y_i^2,\ \Delta C=\sum x_i^3-\sum y_i^3\), with \(\sum x_i=\sum y_i=0\), and let \(N_p\) count this system with both differences zero modulo \(p\). The full local factor is
\[
 \boxed{\displaystyle
  \sigma_p=\frac{N_p-125(p-1)-1}{p^6-p^3}
            +\frac{125(p-1)}{p^5-p^3}.}
\]
In particular \(\sigma_p=N_p/p^6+O(p^{-3})\) uniformly, and \(\prod_{p>5}\sigma_p\) converges to a finite positive number by the first-layer estimate. No higher singular contribution creates an extra logarithm in this averaged local product.

For the primitive-direction criterion of the previous census, impose \(x-y\not\equiv0\pmod p\) coordinatewise (not all entries zero). In that case the exact density at every \(a_0\ge b_0\ge2\) is
\[
 \rho^{\rm prim}_{a_0,b_0}=\frac{N_p-p^4-110(p-1)}{p^6}
             +\frac{110(p-1)}{p^5}H_3(b_0-2).
\]
Thus the higher-lift correction to its first-layer mean is actually \(O(p^{-3})\) uniformly. This matches the bounded all-layer mean of [the concurrent fixed-direction Gauss-sum analysis](https://github.com/eliottcassidy2000/math/commit/b0374e2877ead66588173cdd9c205391c83a736e) and gives its precise complete-box average.

## Exactly which classes are singular?

On the eight-dimensional space with the two linear sums removed, failure of full rank for \((\Delta Q,\Delta C)\) requires a nonzero linear combination of their gradients to vanish there. Equivalently the same nonconstant quadratic or linear polynomial \(2\beta Z+3\gamma Z^2\) is constant on each of the two lists, allowing a different constant for each list. This requires each side to have at most two distinct values.

If such a list has two values \(a,b\), with multiplicities \(k,l=5-k\), its square sum \(Q\) is nonzero: using \(ka+lb=0\), it is \((5k/l)a^2\), with \(a\ne0\). The quadratic satisfied by its entries has \(a+b=C/Q\) and \(ab=-Q/5\). Thus the other list must have the same two values, with the same multiplicities by the linear sum condition. Conversely those paired two-value lists are singular, by taking a polynomial constant on \(a,b\). The singleton case is exactly the all-zero pair. For the two-value case, distinguish the less frequent value, with multiplicity 1 or 2: its \(p-1\) choices fix the other value, and both lists can place it independently. There are
\[
                  S_p=(p-1)\left(\binom51^2+\binom52^2\right)=125(p-1)
\]
such classes. Thus the regular count is \(N_p-S_p-1\). Among the \(p^4\) diagonal residue pairs \(x=y\), exactly \(15(p-1)\) are two-value (one choice of placements rather than two), and one is all-zero. Deleting these diagonal residue pairs leaves \(110(p-1)\) singular classes and \(N_p-p^4-110(p-1)\) regular classes, with no zero-class recursion.

## A split six-variable quadratic at every two-value class

Lift the values \(a,b\) to \(\mathbb Z_p\) with \(ka+lb=0\) exactly. Parameterize the two lists in that residue class by their actual means \(a+ps,a+pt\) in the first cluster, and \(b-p(k/l)s,b-p(k/l)t\) in the second. Within each cluster write each entry as its mean plus \(p\) times a deviation whose cluster sum is zero. There are three deviation coordinates per list, six total; these, together with \(s,t\), give measure-preserving unit-linear coordinates on the scaled eight-dimensional class. Regroup the entries first if the positions of the two residues differ between the lists.

With the other coordinates fixed, \(t\mapsto \Delta Q/p\) is an affine unit-linear map modulo \(p\) (\(-2k(a-b)\) is its linear coefficient) and its higher terms are divisible by \(p\). It is therefore a measure-preserving analytic bijection of \(\mathbb Z_p\). Solve the unique \(t=t_0\) giving exact \(\Delta Q=0\). If the quadratic and cubic precisions are \(a_0\ge b_0\ge2\) and \(\Delta Q\equiv0\bmod p^{a_0}\), the actual \(t\) agrees with \(t_0\bmod p^{a_0-1}\). Changing to \(t_0\) does not change the cubic test, since the unscaled entries change only at depth \(a_0\).

At \(t=t_0\) the residual \(\Delta C/p^2\) is an integral analytic function of the six deviations, with no constant or linear term at their origin. To see its reduction, subtract \(\frac32(a+b)\Delta Q\) from \(\Delta C\) before dividing by \(p^2\). The linear terms cancel and the reduced quadratic is \(\frac32(a-b)\) times the difference of the within-cluster square discrepancies. The contributions of the cluster means cancel modulo \(p\) because \(s\equiv t_0\bmod p\). The deviation quadratic is nondegenerate: the square form on a zero-sum cluster of size \(k\) or \(l\) is nondegenerate because the size is a unit. It is split of dimension six: the form on one list is subtracted from an identical copy on the other.

In fact one analytic change of deviation variables takes the entire residual to a split quadratic over \(\mathbb Z_p\), uniformly in each fixed \(s\). Write it as \(v^\mathsf T M(v)v\) with \(M\) symmetric analytic, congruent modulo \(p\) to its constant quadratic matrix \(M_0\). The restricted power series exist with integral coefficients since \(t_0\) is obtained by a \(p\)-contracting implicit equation. The matrix \(M_0^{-1}M(v)\) is self-adjoint for \(M_0\) and is \(1\bmod p\); its convergent binomial square root \(S(v)\) is also self-adjoint. Then \(v\mapsto S(v)v\) is the identity plus a \(p\)-contracting map, hence bijects every residue precision and preserves Haar measure, and gives exactly \(v^\mathsf T M(v)v=(S(v)v)^\mathsf T M_0(S(v)v)\). A nondegenerate quadratic form that is split mod an odd \(p\) is split over \(\mathbb Z_p\) (lift a hyperbolic basis, or apply the same constant matrix adjustment to a split lift). This is the relative version of the [nonarchimedean Morse step](https://www.numdam.org/article/BSMF_2007__135_4_475_0.pdf#page=9). We may count the split form as \(u_1v_1+u_2v_2+u_3v_3\).

For \(n\ge0\) its normalized zero density at precision \(n\) is
\[
 H_3(n)=(1-p^{-3})\sum_{j=0}^{n-1}p^{-2j}+p^{-2n}.
\]
Indeed the minimum depth of the three \(u_i\) has law \((1-p^{-3})p^{-3j}\), and conditional on depth \(j\), the pairing is uniform in \(p^j\mathbb Z_p\). In particular \(H_3(\infty)=(1-p^{-3})/(1-p^{-2})\).

## Counting with different precisions, and the all-zero recursion

Let \(\rho_{a_0,b_0}\) be \(p^{a_0+b_0}\) times the Haar probability of the two difference congruences, inside the two zero-sum lattices with Haar mass one. For \(a_0\ge b_0\ge2\), the exact recurrence is
\[
 \rho_{a_0,b_0}
 =\frac{N_p-S_p-1}{p^6}
   +\frac{S_p}{p^5}H_3(b_0-2)
   +p^{a_0+b_0-8-a'-b'}\rho_{a',b'},\quad
 a'=(a_0-2)_+,\ b'=(b_0-3)_+ .
\]
The three terms come from the regular classes, the two-value classes, and the all-zero class. A regular class lifts with the two expected independent precisions by the implicit function theorem. A two-value class has mass \(p^{-8}\); the first test costs \(p^{-(a_0-1)}\), and the second costs \(p^{-(b_0-2)}H_3(b_0-2)\). The zero class has mass \(p^{-8}\), but scaling all coordinates by \(p\) lowers the two required precisions by 2 and 3, not by the same amount.

Starting with \(a_0=b_0=m\), the zero-class multiplier is \(p^{-3}\) as long as \(b_0\ge3\). The boundary contribution vanishes in the limit: at \(b_0\le2\) one can ignore the cubic test at loss at most \(p^2\), and the quadratic-only normalized density is uniformly bounded, by the same pairing computation for the split rank-eight form. The residual number of steps grows with \(m\), giving geometric decay. Summing the limiting terms gives the boxed formula.

Finally \(N_p/p^6\) equals the earlier first-layer directional mean plus \(p^{-2}\), since dropping \(x-y=0\) discards exactly \(p^4\) pairs. The earlier \(1+O(p^{-3/2})\) estimate thus applies, and the two explicit higher corrections here are \(O(p^{-3})\). This does not control individual directional factors, the archimedean count, or an integral average over moduli too large for equidistribution.

Exact controls: a direct histogram of zero-sum five-tuples by their two moments gives \(N_7=179851\), \(N_{11}=2228831\). At modulus \(7^2\), the exact number of pairs is \(21694357951\), agreeing with the recurrence and its distinct smooth, two-value and zero contributions. Requiring the difference vector to be nonzero modulo 7 leaves \(21342705090\) pairs at modulus \(7^2\), also exactly as predicted.
