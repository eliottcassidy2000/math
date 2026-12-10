# The largest common cyclotomic factor of a primitive homogeneous Collatz run word

2026-12-10 · Ramanujan. **PROVED in the positive homogeneous two-color formal chart.** Fix \(m>1\). Let an alternating word of positive integral \(U,V\) run lengths have full slope \(T^m\) with \(T=X^A Y^B\), \(A,B>0\) coprime. The word is primitive if it is not a literal proper power. Among such words, allowing any primitive direction \((A,B)\), the largest possible degree **as a polynomial in \(T\)** of the common endpoint divisor is
\[
                  m-1-\sum_{p^e\parallel m}\varphi(p^e). \tag{1}
\]
In fact one construction omits precisely the factors of orders \(1\) and \(p^e\parallel m\), retaining every other cyclotomic factor of \(T^m-1\). This sharpens the earlier [one-lap prime-power rigidity and two-clock construction](collatz_one_lap_cyclotomic_rigidity_20261210.md). It concerns formal homogeneous words and fixed rays, not arbitrary offset charts, growing-run asymptotics, or convergence of Collatz trajectories.

## The horizontal edge packet is binary

Draw the run word as a monotone lattice staircase from \((0,0)\) to \(m(A,B)\), starting with \(U\) horizontal and ending with \(V\) vertical. In the [two-fixed-point normalization](collatz_alternating_affine_ray_content_factor_classification_20261210.md), its endpoint pair is \(1-T^m,S\), where \(S\) is the signed prefix-multiplier sum. If \(E_U\) enumerates the initial vertices of the unit horizontal edges as monomials \(X^xY^y\), the geometric sum within each \(U\)-run gives
\[
                         S=(1-X)E_U .
\]
No \(\Phi_d(T)\) divides \(1-X\), because \(B>0\) and \((A,B)\) extends to a Laurent lattice basis. Thus \(E_U\) has exactly the same cyclotomic divisibility as \(S\) for \(d\mid m\). In particular order 1 never divides \(E_U\), since the transverse packet polynomials have nonnegative coefficients and a nonempty packet has positive value at 1.

Group the edges by exponent class modulo \(\mathbb Z(A,B)\). In one class, the coefficient vector, read modulo \(m\) along \((A,B)\), is binary: strict forward motion and the endpoints prohibit a repeated edge modulo \(m(A,B)\). At \(T\) of order \(d\mid m\), each transverse class can be tested on its own. The discrete Fourier frequencies present in some packet are exactly the trivial frequency and the frequencies whose orders belong to the omitted set
\[
             D=\{d\mid m:\ d>1,\ \Phi_d(T)\nmid S\}.
\]
For the order calculation it suffices that at least one frequency of any omitted order is present; rationality in fact makes all conjugate frequencies present in the same detecting packet.

The least positive clock shift simultaneously preserving all packets is \(P=\operatorname{lcm}(D)\), with \(\operatorname{lcm}(\varnothing)=1\). This is precisely the least shift by \(P(A,B)\) preserving the horizontal edge set of the infinite staircase obtained by periodically extending the word. There is exactly one horizontal edge crossing each integer horizontal unit interval in this infinite staircase. Its height and the next such height recover all intervening vertical edges. Thus the shift preserves the whole staircase, including the initial start-of-\(U\) mark. If \(P<m\), the word is a literal \((m/P)\)-th power, and if the word is a proper power its block slope supplies such a shorter shift. Hence primitivity is equivalent to \(\operatorname{lcm}(D)=m\).

## The sharp omitted-degree cost

If \(m\) is odd or \(4\mid m\), assign each maximal prime power \(p^e\parallel m\) to some member of \(D\) divisible by it. Every assigned totient is at least 2. For each member the product of its assigned totients is at least their sum if it receives two or more, and its actual totient is at least that product. This proves \(\sum_{d\in D}\varphi(d)\ge\sum_{p^e\parallel m}\varphi(p^e)\). The case \(m=2\) is immediate.

The only apparent saving is \(2\parallel m\) with \(m>2\): attaching 2 to one odd factor costs no totient. The naive bound is then one lower than (1) requires. If it were attained, assign all maximal **odd** prime powers to members of \(D\). Every member must receive exactly one: no empty assignment has zero cost, and grouping two distinct odd prime powers has product of totients strictly larger than their sum (the only odd prime power with totient 2 is 3). No extra odd prime factor can occur for free. Thus for each odd maximal prime power \(q\) the omitted set has exactly one of \(q,2q\), and no pure order 2.

A binary packet in cyclic coordinates \((s,(x_q)_q)\in\mathbb Z/2\times\prod_q\mathbb Z/q\) must then have form
\[
 f(s,x)=c+\sum_{q\in D} f_q(x_q)
              +(-1)^s\sum_{2q\in D}g_q(x_q),
\]
where both sums range over the indicated odd maximal prime powers, each term has mean zero, and no factor occurs in both sums. This follows by projecting onto the allowed frequency orders. For a fixed \(s\), at most one of these summands is nonconstant: the minimum and maximum values of two independent nonconstant summands would give at least three distinct sums. If that single term is \(g_q\ne0\), the two rows \(c\pm g_q\) being binary force \(c=1/2\) and all values of \(g_q\) to be \(\pm1/2\). A zero-mean function of that kind cannot live on an odd number of entries. Thus no packet contains any \(2q\) frequency. This contradicts \(\operatorname{lcm}(D)=m\), since its even part would disappear. The binary edge lift restores exactly the one unit of omitted degree lost by the bare Fourier lower bound. Adding the always-omitted degree 1 now proves the upper bound (1).

## A word attaining the bound

Let \(s\) be the number of maximal prime powers of \(m\). Make \(m\) cells. Each starts with the unique marker \(U^4V\); then put one slot for each \(q=p^e\parallel m\), using either \(UVUV^2\) or \(UV^2UV\); finally append \(UV^b\) to make the two total exponents coprime. Explicitly the horizontal total per cell is \(A=5+2s\) and one may take \(b=2A+1-(1+3s)>0\), giving \(B=2A+1\). The marker is the only \(U^4\)-run in the cell and all boundaries alternate. Both slot options have the same slope \(X^2Y^3\), so every cell has primitive slope \(T=X^A Y^B\).

In the \(q=p^e\) slot use the second option exactly at clock indices \(k\) with \(0\le k\bmod q<p^{e-1}\). Its schedule polynomial is
\[
             \frac{T^m-1}{T^q-1}
                    \frac{T^{p^{e-1}}-1}{T-1}.
\]
Among nontrivial orders dividing \(m\), this vanishes everywhere except at \(q\). Each slot difference in \(S\) is the slot-prefix monomial times \(X Y(1-X)(1-Y)\), with sign depending on the slot orientation. To check this, the common first \(U\)-run contributes \(1-X\), and the second contributes \(XY(1-X)\) or \(XY^2(1-X)\). Equal full slot multipliers make all differences add, with no cross term between slots. The difference is nonzero at its surviving order \(q\), since neither \(1-X\) nor \(1-Y\) is a factor of \(\Phi_q(T)\). The constant-cell schedule contributes zero at every nontrivial order. Therefore \(D\) is exactly the set of maximal prime powers, and the lcm criterion makes the word primitive. Its exact common divisor, up to a Laurent unit, is
\[
                  \frac{T^m-1}
                        {(T-1)\prod_{p^e\parallel m}\Phi_{p^e}(T)}.
\]
For instance at \(m=12\) its degree is 7 (orders \(2,6,12\)); the two-clock family had degree 6. At \(m=30\) the optimal degree is 22. Along each such fixed homogeneous ray with the multiplicatively independent Collatz multipliers, the existing [endpoint gcd rate transfer](collatz_alternating_affine_ray_content_factor_classification_20261210.md#1-a-finite-algebraic-test-and-its-rate) divides the displayed degree by \(m\) to give the logarithmic gcd proportion. It gives no orbit conclusion.

The [exact replay](../../04-computation/experiments/collatz_optimal_cyclotomic_content_20261210.js) exhausts all binary strings at clocks 2–15, closes their detected-order masks under unions, and separately decodes both the unsigned edges and the signed prefixes for the explicit words at clocks 2–72. Run it with Node; polynomial divisibility uses BigInt throughout.

Archive draws: [S202's physical binary classification](../../00-navigation/S202.md) suggested replacing signed response data by a literal binary edge census; [S238's cyclic-orbit costs](../../00-navigation/S238.md) suggested separating an lcm obstruction from the realizability of its cheapest components; [S268's composable response states](../../00-navigation/S268.md) suggested independently switchable common-slope slots. The closest hostile is the half-occupied odd row: formally weighted Fourier packets can evade it, so the argument does not silently extend to arbitrary rational-offset words.
