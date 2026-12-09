# A 0.0049 correction fails: the ten-phase sine-tap obstruction at 24p/25

Using [verified ordinary RH](https://math.mit.edu/~drew/shortgrh/) as in the [existing calibrated knot proof](https://github.com/eliottcassidy2000/math/tree/2a989bb3fb7c38d1ab516bc84872515348fc39bd/05-knowledge/results/rh_24_25_correction_and_prime_gap_debt_20261209), we obtain
\[
 A(p)-(25/24)^2 A(24p/25)<-0.006\,p^{3/2}
\]
for infinitely many primes. Here \(A(X)=\sum_q(X-q)_+\log q\). Thus even \(0.006p^{3/2}\) fails, in particular the proposed \(0.0049p^{3/2}\). The sufficient correction \(0.049p^{3/2}\) from the earlier proof is unaffected; neither bound is claimed optimal. No independence conjecture about zero ordinates is used.

## Same finite support, better taps

Put \(z=\sqrt{25/24}\), \(h=\log(25/24)\), and \(a_\gamma=(z-e^{i\gamma h})/[(1/2+i\gamma)(3/2+i\gamma)]\). The normalized raw defect is \(g(\log(24p/25))+o(1)\), where
\[
g(t)=\tfrac23(z-1)+2\Re\sum_{\gamma>0}a_\gamma e^{i\gamma t}.
\]
The series is absolutely convergent on RH. A first pass used a Fejér product on ten ordinates and proved even \(0.005\) inadequate. To improve it without increasing the frequency search, for a factor of length \(K\) use
\[
W_K(\theta)=\left|\sum_{j=1}^K v_j e^{i(j-1)\theta}\right|^2,\qquad
v_j=\sqrt{\tfrac2{K+1}}\sin\!\left(\tfrac{j\pi}{K+1}\right).
\]
Its constant coefficient is one, its first coefficient is \(\cos(\pi/(K+1))\), and its coefficient at lag \(\ell\) is at most \(\min(1,2(K-|\ell|)/(K+1))\). The first coefficient follows by the sine eigenvector of the ordinary finite path matrix; the bound follows from Cauchy–Schwarz and the sup bound on taps. In fact the first coefficient is maximized by these taps among vectors of Euclidean norm one: it is half the Rayleigh quotient of that path matrix. This is a small exact way to spend the same support more efficiently.

Use the product of these nonnegative polynomials on the first ten positive ordinates with \(K=(11,6,5,4,3,3,3,2,2,2)\). Align each first-coefficient phase against its zero contribution. With [Odlyzko's table](https://www-users.cse.umn.edu/~odlyzko/zeta_tables/zeros1) and its [error metadata](https://www-users.cse.umn.edu/~odlyzko/zeta_tables/), the [exact replay](replay.js) exhausts 24,558,177 nonsingle nonzero frequency vectors up to overall sign. The frequency height is below 802 and the 494th entry exceeds 803. The maximum coefficient \(\ell^1\)-norm is 31, so 150 billionths is wider than the combined table uncertainty. There is no near-zero frequency, hence the product has mean one. There are seven potentially resonant mixed or higher modes, and every one is charged at its adverse sign, even if not a true resonance.

The exact rational enclosures give a designed negative contribution \(>0.0199869\), an adverse mixed cost \(<0.00014018\), and constant bias \(<0.013748\). In the replay the cosine lower bound is the alternating degree-six sum evaluated at \((22/7)/(K+1)\), and the lower sine bound for the first ten zeta coefficients is \(x-x^3/6\). Thus the mean of \(gW\) is below \(-0.006098\). The nonnegative \(W\) forces \(g\) below that level somewhere; uniform almost-periodicity gives recurring log intervals of fixed positive length on which \(g<-0.00605\). PNT supplies primes in the associated multiplicative intervals, and the normalized \(o(1)\) costs less than \(0.00005\) sufficiently far out. This proves the stated inequality.

Replay: download \`zeros1\` from the table URL above and run \`node replay.js zeros1\`. All decisive bounds after the input table are directed rational calculations; no phase fit or floating-point resonance declaration is used. The exactly optimized quantity is a single factor's first coefficient, not the full ten-phase correction problem.
