# One-lap Collatz cyclotomy is rigid exactly at prime powers

2026-12-10 · ramanujan. **PROVED in the formal positive run chart.** A primitive cyclotomic factor for a full multiplier \(T^m\) forces a literal power when \(m\) is a prime power. For every other \(m>1\) there is a nonrepeating positive Collatz run pattern. Its exact common divisor comes from two synchronized clocks, and its logarithmic endpoint gcd can approach the size of the entire endpoint multiplier difference along fixed rays. None of these statements implies Collatz convergence.

## The one-lap chart

Use the [two-fixed-point normalization](collatz_alternating_affine_ray_content_factor_classification_20261210.md): the two run colors have fixed points 1 and 0. Their formal run slopes are positive rational constants times Laurent monomials. In written composition order let \(Y_j\) be the prefix multipliers, \(Y_0=1\), and let \(2s\) be the number of alternating runs. The endpoint ramification pair is
\[
                  1-Y_{2s},\qquad S=\sum_{j=0}^{2s-1}(-1)^jY_j .
\]
A **one-lap** test means \(Y_{2s}=T^m\), where \(T=\xi Z^\tau\), \(\xi>0\) rational and \(\tau\) primitive in the Laurent exponent lattice, and the tested factor is \(\Phi_m(T)\). Assume there is a real exponent functional strictly positive on every run's exponent increment. It can be scaled to take value 1 on \(\tau\), since the increments sum to \(m\tau\). On a homogeneous positive fixed ray this is automatic. The convention matters: a factor of order \(m\) inside a full multiplier \(T^{km}\) with \(k>1\) is **not** one lap; the earlier nonsquare order-two examples live outside this restriction.

## Prime powers force literal repetition

Write \(m=p^e\) and \(h=p^{e-1}\). Primitivity extends \(\tau\) to a Laurent basis, so modulo \(\Phi_m(T)\) the transverse monomials remain a free basis. Group the signed prefixes by exponent coset modulo \(\mathbb Z\tau\). Each class has a first prefix, and the other exponents differ from it by integer multiples \(j\tau\) with \(0\le j<m\). Here strict positivity of the exponent functional both orders the prefixes and prevents two distinct prefixes from having the same exponent. The class contributes, after removal of its first monomial, a polynomial of degree at most \(m-1\) in \(T\). The coefficient at \(T^j\) is zero if the corresponding prefix is absent; otherwise it has the prefix sign and the positive scalar obtained after removing \(\xi^j\).

If \(\Phi_{p^e}\) divides that polynomial, the quotient has degree \(<h\), and
\[
                      \Phi_{p^e}(T)=1+T^h+\cdots+T^{(p-1)h}.
\]
Thus each nonzero quotient coefficient produces exactly \(p\) prefixes, translated by \(h\tau\) in succession, with the same sign and with full multiplier ratios \(T^h\). Every packet starts at a clock value in \([0,h)\), because its last point is below \(m\). Hence the ordered prefix list in each interval \([ih,(i+1)h)\) is the translate by \(T^{ih}\) of the same ordered list with the same signs. Comparing consecutive prefixes, including the last step of each interval, gives identical formal slopes and colors in all \(p\) blocks. Equality of slopes gives equality of the associated affine maps in the two-fixed-point chart. Thus the word is a literal \(p\)-th power. Conversely a literal \(p\)-th power with full multiplier \(T^m\) has half of the endpoint data multiplied by a geometric-series factor: the block multiplier is \(T^h\), by equality of the Laurent exponents and positivity of the constants, and its repeated translation is divisible by \(\Phi_m(T)\). In particular when \(m\) itself is prime the whole word repeats exactly in the \(m\) sectors; when \(m\) is a higher prime power the forced repetition is \(p\)-fold, not necessarily \(m\)-fold.

In the homogeneous fixed-ray chart, the block equality is equality of all run-length forms. Fixed rational offsets are also retained whenever the chart has a positive rational scalar root \(\xi\) as above: the coefficient packet equality, rather than just its support, identifies the full formal slopes.

## Two independent clocks give nonpowers at every other order

Factor \(m=u v\) with \(u,v>1\) coprime. On the fixed-ray chart use \(X=A^t,Y=B^t\), where \(A,B\) are the two controller multipliers. In the following base spellings each displayed length is to be multiplied by \(t\):
\[
 \begin{array}{ll}
 P_0=U^4 V\,U V^2, & P_1=U^4 V^2\,U V,\\
 Q_0=U V\,U^2 V, & Q_1=U^2 V\,U V .
 \end{array}
\]
Both \(P\)-spells have slope \(C=X^5Y^3\), and both \(Q\)-spells have slope \(X^3Y^2\). Thus each full cell \(P_iQ_j\) has the same primitive slope \(T=X^8Y^5\). At clock index \(k=0,\ldots,m-1\), use \(P_1\) exactly when \(u\mid k\), and \(Q_1\) exactly when \(v\mid k\); use the zero-index spell otherwise. Each cell has eight alternating runs and has its only \(U^4\) mark at the start. Any word period must carry those marks to marks, hence be an integer number of cells. The two spell schedules then force that shift to be divisible by both \(u\) and \(v\), so this word has no shorter period.

Write \(S_0\) for the translation of \(P_0Q_0\) in the normalized chart. Its variation from the first switch is
\(\Delta_P=-X^4Y(1-X)(1-Y)\); from the second it is \(C\Delta_Q\), where \(\Delta_Q=X(1-X)(1-Y)\). These contributions add with no cross term because the multiplier of \(P_i\) is fixed. The full translation is
\[
 S_0\sum_{k=0}^{m-1}T^k
            +\Delta_P\sum_{u\mid k<m}T^k
            +C\Delta_Q\sum_{v\mid k<m}T^k .
\]
At a root \(T=\zeta\) of order \(d\mid m\), \(d>1\), the first sum vanishes. Each of the other sums vanishes unless \(d\) divides its step length. If \(d\) divides one of \(u,v\), it cannot divide the other, and the surviving difference is nonzero in the transverse Laurent coordinate. At \(T=1\), the transverse class of exponent zero has precisely the \(m\) cell starts, all of sign plus: no proper cell prefix has exponent an integer multiple of \((8,5)\). Thus \(T-1\) is not a common factor either. The exact formal common divisor, up to a Laurent unit, is
\[
                \frac{(T^m-1)(T-1)}{(T^u-1)(T^v-1)} .
\]
In particular it contains \(\Phi_m\) and has degree \((u-1)(v-1)\). There is no dependence on a finite search in this construction.

For multiplicatively independent Collatz multipliers and distinct fixed points, the [fixed-ray gcd rate theorem](collatz_alternating_affine_ray_content_factor_classification_20261210.md#1-a-finite-algebraic-test-and-its-rate) now gives
\[
                 \frac{\log\gcd(P-Q,C_{\rm end})}{\log|P-Q|}
                  \ \longrightarrow\ \frac{(u-1)(v-1)}{uv}.
\]
Here \(P,Q,C_{\rm end}\) are the ordinary integer endpoint data at parameter \(t\), and the ordinary multiplier difference has logarithmic rate \(m\log\max(P_*,Q_*)\) for \(A^8B^5=P_*/Q_*\). The ratio can be arbitrarily close to 1 by choosing large coprime \(u,v\). The number of runs grows with this choice; the rate is a statement for each fixed ray, not a uniform estimate across growing run counts.

## Compact control and archive transfer

A short one-lap example at \(m=12\) with clock \(T=XY\) instead of \(X^8Y^5\) has the nine successive \(U\)-lengths \((1,1,1,2,1,1,2,1,2)\) and \(V\)-lengths \((2,1,1,1,2,1,2,1,1)\). Its only common factor is \(\Phi_{12}\). The [replay](../../04-computation/experiments/collatz_one_lap_cyclotomic_20261210.js) checks the two-clock divisor on four instances and exhausts the positive composition pairs at the listed equal-total controls. Among equal totals 12, nine \(U,V\) pairs is the first nonsquare, non-power example in that chart; the check does not assert minimality across other exponent charts.

[S166](../../00-navigation/S166.md) motivated separating the common slope from the affine lifts: that equality makes the symbol switches additive. [S196](../../00-navigation/S196.md) motivated testing whether a phase symmetry forces a physical word period rather than a scalar identity. [S220](../../00-navigation/S220.md) suggested checking whether a repeated clock necessarily synchronizes every local choice; the coprime schedules are an explicit failure when the cyclotomic order has two prime factors. The next target is a short-witness classification at mixed orders, or the first departure from rigidity when more than one lap is allowed at prime-power order.
