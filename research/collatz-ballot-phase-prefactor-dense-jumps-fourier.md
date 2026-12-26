# Exact bit ballot has a nonconstant rotation-phase prefactor

This extends [the exact literal physical census](https://github.com/eliottcassidy2000/math/commit/4e1382d29e51e4610bc1060c213f3e3f3e0e5bfc) and [macro-prefix identity](https://github.com/eliottcassidy2000/math/commit/3dbbe3c48d1925c172c9c734063924f48036f7c7). It brings the [valuation-quotient phase language](https://github.com/eliottcassidy2000/each-problem/commit/d7e8b2df0dd329d69b69a89a8db5f561b7bc76cf) and [the phase-only Fourier collision](https://github.com/eliottcassidy2000/each-problem/commit/a3d255cfc77d4e4d9445fddb448a2e3aafbfda33) into the Collatz counting problem. The power and square-root exponent do not describe the full sharp asymptotic: the coefficient is an explicit nonconstant bounded-variation function with dense jumps.

Write p=log2/log3, r=(1-p)/p in (0,1), R=2^H(p), K=1/((1-r)sqrt(2pi p(1-p))). Let A_m be the exact first-descent bit census, B_m the binomial upper tail as before, a_m=A_m/R^m and b_m=B_m/(mR^m) for m≥1. Define the periodic function
  g(theta)=K r^(1-theta) for 0<theta<1,
with g(0)=K (the ceil-at-integer convention). Stirling's formula at h=ceil(pm), followed by the geometric binomial tail (successive binomial ratios approach r), gives uniformly in m:
  m^(3/2)b_m = g({pm})+o(1).
Indeed the first term has factor r^(ceil(pm)-pm); for any fixed number of tail terms the ratios converge uniformly, and a fixed geometric majorant controls the rest. From the fluctuation identity we have A(z)=sum_m a_m z^m=exp(sum_{m≥1} b_m z^m), so sum a_m<infinity. Define
  F(theta)=sum_{j≥0} a_j g({theta-pj}).
Then **m^(3/2) A_m/R^m = F({pm})+o(1)**, with no excluded fractional-part subsequence.

Proof of the limit. Put w_m=m^-3/2 for m≥1; w*w≤Cw, so b^{*k}≤K0^k C^(k−1)w for some K0. For fixed k, take a cutoff J and separate compositions of m in which one large part is m−j with sum j≤J of all other parts. For m>2J such a part is unique. After multiplying by m^1.5 their contributions are, up to o(1),
  k sum_{j≤J} (b^{*(k−1)})_j g({p(m−j)}).
For the remaining compositions a maximum part is≥m/k, and at least one of the other k−1 parts is>J/(k−1). Fix their indices, sum over every other part (the maximum part is then forced), and bound its weight by K0(m/k)^−1.5. The tail sum of the designated other part is O_k(J^-1/2), while the remaining factors have finite total mass. Thus the normalized remainder is O_k(J^-1/2). The case k=1 is the direct Stirling estimate (b^{*0} is delta at0). Let J→infinity. Finally sum with 1/k!: the convolution majorant gives uniform summable domination, and the series on the right is exactly F because k/k!=1/(k−1)!. This proves the full phase law.

## Dense jump and Fourier registers

Since each g is bounded and of bounded variation, the absolutely convergent sum defining F converges uniformly and is of bounded variation. The points {pj} are distinct and dense. At {pj}, its right limit minus left limit equals exactly −K(1−r)a_j; all other terms are continuous at that point and the infinite tail converges uniformly. In particular the jump at zero has magnitude 1/sqrt(2pi p(1-p))≈0.82673256, because a_0=1. There is no single limiting scalar coefficient. Along {pm} approaching zero from either side, the scaled counts approach the respective unequal one-sided limits. This is a genuine phase effect on the count of ordinary integers in a full dyadic annulus, not a separate random-phase model.

With convention Fourier coefficient integral F(theta)e^(−2pi i l theta), put lambda=−log r:
  g_hat(l) = 1/[sqrt(2pi p(1-p)) (lambda−2pi i l)]
  F_hat(l) = g_hat(l) exp(sum_{j≥1} b_j e^(−2pi i l pj)).
The exponential is nonzero for every integer l. Thus **every Fourier harmonic survives**, even though one scalar entropy exponent is shared. The exact macro identity transfers it to R_n=D_n−1, with phase {pR_n}. Note that p= a/(a+1), and R_n=(a+1)n−{an}; more precisely R_n=(a+1)n−{an} since ceil(an)−1=floor(an); hence {pR_n}={an−p{an}}=(1−p){an}. The macro sampling visits a smaller phase interval [0,1−p], not the whole circle. Its endpoints also retain the dense jump structure there.

That last identity is the repeated-cut ledger in an actual integer counting problem: bit versus macro clocks see different phase support, and a common exponential rate is not a common complete asymptotic. The [short-period phase-wall integration](https://github.com/eliottcassidy2000/math/commit/91ad99ba1799826b6c2cef4887e43dfef6b673c5) already prices the actual rank position rather than a crude maximum. The [tournament odd-cycle logarithmic grammar](https://github.com/eliottcassidy2000/math/commit/79050227149f6a835d7cec1063771993490f155e) similarly retains the entire factor inventory. Here the exponential inventory convolution preserves every phase harmonic, not just the scalar count. No eventual convergence or new individual stopping-time exclusion is asserted.
