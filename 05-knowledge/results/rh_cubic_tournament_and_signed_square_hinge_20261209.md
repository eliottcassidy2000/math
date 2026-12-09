# The cubic filter is a marked transitive \(K_4\): signed hinges, divisor cubes, and the 25/24 sign

2026-12-09. **PROVED:** marked four-score rigidity, nonuniform signed-square extension, mixed divisor-cube identities, a new weighted \(25/24\) criterion using the cubic log-zeta filter, and a failure of the corresponding spatial cubic sign. **FINITE-EXACT:** six third edge-flips of the archived neutral square. None is an independent proof of RH.

Inheritance: the [signed \((-1,5,-7)\) hinge](marked_24_fork_aliquot_and_signed_hinge_20261207/README.md), [24-atlas square hinge](twenty_four_breadth_first_atlas_20261207/SQUARE-HINGE.md), [THM-442's additive third difference versus multiplicative path count](../../01-canon/theorems/THM-442-pfaffian-translator-IE-tiling-third-difference-and-maxH-minimal-pfaffian.md), [THM-1805's signed transitive Vandermonde](../../01-canon/theorems/THM-1805-the-vandermonde-is-a-signed-tournament-sum-intransitivity-cancels.md), [THM-2033's confluent test](../../01-canon/theorems/THM-2033-the-nc2-wall-is-the-confluent-transitivity-vandermonde.md), the [prior 220/820 clock](aliquot_220_820_log_zeta_twelve_clock_20261209.md), and [24/25 atlas](rh_twenty_four_twenty_five_transfer_atlas_20261209.md). The orbit sign, tournament direction, and zeta phase are different registers.

## 1. The exact four-vertex dictionary

With vertices \(0,1,2,3\) in **sample** order, direct the tournament from earlier to later in the different, dominance order \(2\succ0\succ3\succ1\). Then
\[
 d^+=(2,0,3,1),\qquad 2d^+-3\mathbf1=c=(1,-3,3,-1).
\]
For any marks \(f_i\), \(\sum c_i f_i=\sum_{i\to j}(f_i-f_j)\). The coefficient is literal net wins, not the Pfaffian, path count, 3-cycle count or the score of the cyclic \(3+1\) frame. The sample order remains indispensable: forgetting it loses which functions are quadratic. Reversing all arrows reverses this filter but preserves the four-dimensional Pfaffian. On the three-edit Boolean cube it is also the parity sum \(\sum_{S\subseteq[3]}(-1)^{|S|}f(S)\) **if** \(f(S)=f_{|S|}\). A nontied edge orientation does not assert that rank collapse on a physical cube.

**Rigidity.** Suppose at four distinct ordered real abscissae \(x_0<x_1<x_2<x_3\) a simple tournament's centered score annihilates all polynomials of degree at most two. The only one-dimensional null vector is the divided-difference stencil \(v_i=1/\prod_{j\ne i}(x_i-x_j)\), by interpolation; its signs alternate. Moreover \(|v_0|<|v_1|\) and \(|v_3|<|v_2|\), by comparing the two endpoint gaps in the products. All centered scores lie in \(\{-3,-1,1,3\}\), so the two outer magnitudes must be 1 and the inner magnitudes 3. Thus the score is \(\pm c\). Write the gaps as \(a,b,d>0\) and translate \(x_1=0\). The linear condition is \(a+d=2b\); then the quadratic condition is \(a^2+3b^2-(b+d)^2=6b(a-b)=0\). Thus \(a=b=d\). Conversely equal spacing gives \(c\), and its distinct scores force the stated transitive tournament or its reverse. This is a local cofactor counterpart of THM-1805, not a repackaging of its polynomial sum over many tournaments.

**Why order four is special.** At \(m+1\) equally spaced abscissae the primitive maximal-order stencil is \((-1)^j\binom mj\). A centered-score realization proportional to it must have integer proportionality (the endpoint coefficient is 1) and coordinate magnitudes at most \(m\). For \(m\ge4\) the middle coefficient is larger than \(m\); at \(m=2\) centered scores are even, forcing a factor of at least 2 and again exceeding the bound. The only nonzero simple-tournament realizations of this maximal-order rule are \(m=1,3\). Weighted orientations can go further.

## 2. Extend the signed hinge, without faking an equally spaced fourth point

The archived ordered signed marks \((-1,5,-7)\) follow signed displacements \(+6,-12\), while their squares have increments \(24,24\). In the [signed Collatz control](repair_algebra_minus_one_and_wilson_dictionary_20261014.md), \(-1\) is fixed, \(5\to1\), and \(-7\leftrightarrow-5\); the triple is not an orbit. Its square projection forgets that distinction.

For a fourth integer sample \(y\) at the next unit slot, the signed read is \(-37-y\), while the square read is \(73-y^2\). The signed annihilator demands \(y=-37\); the squared annihilator has no integer solution. If the extension agrees with the odd labels, the closest square is \(81\), giving defect \(-8\). The left-hand equally spaced square extension would require \(-23\). These are fixed-hinge statements, not an appeal to the global four-squares theorem.

There is a canonical **nonuniform** extension on the same line of square values: \(1+24j\) is a square exactly when the square root is coprime to 6. After the positive roots \(1,5,7\) the next is 11, at \(j=5\). On \(j=(0,1,2,5)\) the primitive stencil is \((6,-15,10,-1)\), annihilating all quadratics in the actual slot \(j\), and in particular \(1,25,49,121\). It is not the equally spaced filter. More generally for \(j=(0,1,2,n)\), \(n>2\) integral, the primitive signed stencil is
\[
 \left(\binom{n-1}{2},-n(n-2),\binom n2,-1\right).
\]
For \(n=5\) an exact weighted realization retains the **same** dominance order. Give \(0\to1,2\to1,3\to1\) weight 5 and \(2\to0,0\to3,2\to3\) weights \(1,2,4\). Net weights give the four coefficients. Maximum edge weight 5 is optimal since the sink must receive net 15 from three incident edges. The signed read on \((-1,5,-7,\pm11)\) does not vanish. The order is a carrier for the stencil, not a substitute for weights or for sample coordinates.

## 3. Physical edge cubes and the 220/820 divisor cubes

Take the old neutral edge square with masks \((226,248,115,21,97,72,136,60)\), switches \(a=\{1,7\}\), \(b=\{4,5\}\), and \((389,401,401,413)\). With a disjoint third switch \(e\), the cubic parity sum is mixed \(ab\)-difference on the bottom minus that on top. Only Hamilton paths using all three marked pairs survive the parity sum; their direction signatures can cancel even at nonzero path traffic. All six extensions are:

| \(e\) | top four counts in order \((e,ae,be,abe)\) | bottom minus top mixed difference |
|---|---|---:|
| 02 | \(401,419,421,439\) | 0 |
| 03 | \(325,351,351,381\) | -4 |
| 06 | \(463,449,449,441\) | -6 |
| 23 | \(249,239,239,227\) | 2 |
| 26 | \(493,491,491,485\) | 4 |
| 36 | \(317,351,317,355\) | -4 |

Thus the same neutral face has both neutral and nonneutral cubic extensions; neutrality does not make the cube rank symmetric. For 02 the all-three-use counts in orientation-mask order are \((8,15,7,12,8,13,7,10)\), yielding nonzero traffic 80 and cubic zero. Replay: enumerate the \(8!\) permutations; discard those with a consecutive unmarked arc contrary to the fixed board; on marked pairs record which were used and which in reverse; for a switch mask \(S\), count a permutation iff its used-and-reversed mask equals \(S\) intersect its used mask. This is a physical **edge-reversal cube**, not a disjoint vertex-presence cube of [THM-5124](../../01-canon/theorems/THM-5124-additive-rigidity-of-the-path-count-on-presence-cubes.md), whose no-additive-cube conclusion has a different hypothesis.

A third *arithmetic* move is available on the original \((2,4,10,20)\) divisor square. At base \(2^{a-1}\) use three commuting labels \(2,p,r\), with distinct odd primes \(p,r\). For the conventional mixed difference \(\Delta=\sum_S(-1)^{3-|S|}f(S)\) (opposite sign to the displayed cubic), multiplicativity on coprime factors gives
\[
 \Delta\sigma=2^apr,\quad
 \Delta\operatorname{id}=2^{a-1}(p-1)(r-1),\quad
 \Delta s=2^apr-2^{a-1}(p-1)(r-1).
\]
At \(a=2,p=5\) these are respectively \((220,80,140)\) for \(r=11\) and \((820,320,500)\) for \(r=41\). This is an exact shared extension of the aliquot square and the two factorizations, not a new aliquot orbit relation. If \(r=p\), the two labels still commute but the \(\sigma\) factor for that pair becomes \(p^2-p\) rather than \(p^2\); repeated-prime directions cannot be treated as independent factors.

## 4. Same four slots in log zeta: the cubic clock still proves the 25/24 criterion

Interpret the bins as exponent dilations \(1,2,3,4\), not as steps in \(X\). The inherited coefficients \((1,-5,7,-3)\) are the **same tournament with two heavier edges**: add 2 to the weights on \(2\to1\) and \(2\to3\) in zero-based labels, retaining all other weights 1. In general adding \(k-3\ge0\) to these two arcs gives \((1,-k,2k-3,2-k)\), with exponent polynomial \(u(1-u)^2(1-(k-2)u)\). Only \(k=3\) has the triple root at 1; the prime and square weights are \(1,1-2k\). The old \(1,-9\) clock was \(k=5\).

For the unweighted tournament \(k=3\),
\[
 Z_c(s)=\frac{\zeta(s)\zeta(3s)^3}{\zeta(2s)^3\zeta(4s)},\qquad
 b_c(m)=1-6[2\mid m]+9[3\mid m]-4[4\mid m].
\]
The mean on its period 12 is zero, but \(b_c(1)=1,\ b_c(2)=-5\). At \(x=p^{-s}\) the local factor is
\[
 R(x)=\frac{(1+x)^4(1+x^2)}{(1+x+x^2)^3},\qquad
 \frac{d}{dx}\log R(x)=\frac{(1-x)^3}{(1+x)(1+x^2)(1+x+x^2)}.
\]
The cubic occurs in the exact numerator, not just as a Taylor approximation. In particular \(\log R(e^{-t})=\log(32/27)-t^4/48+O(t^6)\) at the local endpoint, using the evenness in \(t\). This is a statement about the indicated local Euler factor and is not a cancellation of the global pole.

Let \(A_c\) be the prime-power area with weights \(b_c(m)\log p\). **RH iff \(A_c(25X/24)-(25/24)^2A_c(X)\ge0\) eventually on \(X=24p/25\).** For the converse use the [signed clock to first-prime chord comparison](rh_twenty_four_twenty_five_transfer_atlas_20261209.md): \(A_c-A=O(X^{3/2})\) by Chebyshev, and the ordinary first-prime contrast has only the \(24p/25\) upward knots. The relaxed bound extends between knots by concavity and Bertrand; the pole test applies without a short-gap estimate.

For the forward estimate the cubic clock has \(A_c=A_\Lambda-6A_2+O(X^{4/3}\log X)\). The inherited first Riesz mean on RH therefore gives \(A_c(X)=X^2/2-X^{3/2}(4+S(\log X)+o(1))\), with absolute sum of coefficients of \(S\) bounded by \(C=2+\gamma_E-\log 4\pi<.0462\). Bounding both phases separately almost works but loses the sign. Use the one first pair \(14<\gamma_1<15\) from the [inherited first-ordinate enclosures](rh_torus_outgoing_prime_knots_20261208/README.md). Put \(L=\sqrt{25/24}\), \(h=\log(25/24)\). For that pair its unfiltered mass is \(\ge 2/\sqrt{225.25\cdot227.25}>.008839\) and
\[
 \frac{|L-e^{i\gamma_1h}|}{L+1}\le
 \frac{\sqrt{(L-1)^2+L(15h)^2}}{L+1}<.307 .
\]
Use the trivial ratio \(1\) for all other zeros. The combined normalized oscillatory budget is then \(C-.008839(1-.307)<.040075\), whereas the normalized square bias is \(4(L-1)/(L+1)>.04082\). Restoring the normalization gives a lower margin \(>.0015X^{3/2}-o(X^{3/2})\). This reduction from the old \(-9\) square row to \(-5\) uses one actual phase, not a proof of unconditional sign.

## 5. Hostile control: the spatial cubic is a different operation and oscillates

Now set \(q=24/25\) and \(F_c(X)=A_c(X)/X^2\), and use the same four coefficients on **spatial** readings \(F_c(q^j X)\). Its Mellin multiplier is \((1-q^z)^3\), \(z=s-1\). This is not the filter on Euler exponent rows in §4. On RH, normalize by \(X^{1/2}\). The resulting real uniformly almost-periodic leading term has mean \(4(q^{-1/2}-1)^3<.000036\), but its complex Fourier coefficient at the first zero has modulus
\[
 \frac{|1-q^{-1/2+i\gamma_1}|^3}{|\rho_1(\rho_1+1)|}>.0007 .
\]
Indeed the numerator is at least \((2\sin(14h/2))^3\) with \(14h/2<15h/2<\pi/2\), and the denominator is \(<227\). Multiplicity can only increase the coefficient. For any nonnegative almost-periodic function its Fourier coefficient modulus is at most its mean, by averaging against the phase. Hence the leading term has a negative value, and its positive mean supplies a positive value. Uniform recurrence and the \(o(1)\) remainder give both signs arbitrarily far out; both persist on log intervals and so also on a scaled prime mesh by PNT. The same RH obstruction is stronger if \(F_c\) is replaced by the ordinary first-prime \(F\), whose bias is only \(2/3\).

If RH fails, either eventual sign on all real \(X\) is also impossible: Landau applies to either choice of sign, because the cubic multiplier kills the real pole but leaves every pole in \(-1/2<\Re z<0\). This last argument is for the real read; it is not using a prime-mesh interpolation theorem for the spatial cubic. The same transitive tournament can therefore support a useful **Euler-row** sign and an obstructed **spatial** sign. The operator, its coordinate labels, and the retained phase information decide which.

## Search and next test

Repository search expanded cubic filter, third difference, Pascal/binomial tournament, Vandermonde transitivity, presence cubes, signed hinge and square hinges. The retrieved tiling/presence line was tested against physical edge switches; the confluent Vandermonde line was tested against changing sample locations; the signed-square line was continued to the first re-entry at 121. The concurrent signed half/prime hinge and compact filter were used for the pole-versus-knot distinction, not treated as independent RH proofs. One useful next target is positivity of the cubic Euler row by a **prime-position** estimate strong enough to replace the first-pair argument conditioned on RH. Strengthening a local Euler factor inequality or imposing four-vertex transitivity by itself does not provide that estimate.
