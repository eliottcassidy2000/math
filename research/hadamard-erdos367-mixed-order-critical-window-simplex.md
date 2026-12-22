# The critical-window simplex of mixed powerful parts (Erdős 367 / 935)

Builds on [Heraclitus's all-r finite-box theorem](https://github.com/eliottcassidy2000/math/blob/e1cb0f886d54ac5bdf7303cd0aa5148960a9cbc4/research/heraclitus-erdos367-935-full-part-tail-Euler-constant-polylog-window.md) and [the equal-order simplex law](https://github.com/eliottcassidy2000/math/commit/95d78ed07545816fe77c5f48485f82dc4c93f1a9). Instead of classifying a fixed winner among exponents, keep the named sites and let their slopes approach a tie on the actual log-height scale.

## Theorem (uniform bounded critical window)

Fix distinct nonnegative offsets a_i, integer orders r_i>=2, a common alpha>0, and k>=1. At each site let X_i=B_(r_i)(n+a_i), the product of full prime powers whose exponents are at least r_i. Put alpha_i=(r_i-1)/r_i, L=log T, and
    w_i(L)=alpha_i/(alpha+lambda_i/L), c_i(L)=r_i w_i(L).
The lambda_i are real and range over any fixed compact box; L is sufficiently large. Let V_L=prod X_i^w_i(L), and define
    H=prod_p (1-1/p)^k E_p[prod_i p^(alpha_i e_(p,i))],
where e_(p,i)=v_p(n+a_i) if that valuation is >=r_i, zero otherwise, and E_p uses one Haar residue n at that prime.

In the independent-prime CRT law,
    Pr(V_L>T) ~ H T^(-alpha) L^(k-1) / (alpha prod_i c_i(L)) * I(lambda),
    I(lambda)=int_(Delta_(k-1)) exp(-sum lambda_i x_i) dx_1...dx_(k-1).
For k=1 the integral is exp(-lambda_1). On the event V_L>T, the named shares w_i log X_i / log V_L converge jointly to the simplex density exp(-lambda*x)/I(lambda), and the log overshoot log(V_L/T) to Exp(alpha), independently. Any finite bank of prime residue marks is asymptotically independent of these two geometric observables; its p-adic law is exactly the limiting tilt prod_i p^(alpha_i e_(p,i)), normalized at each prime. Across primes the tilted marks remain independent.

More precisely the errors in these weak-law comparisons are uniform for lambda in a compact set. In an integer box [X,2X], all the same asymptotics hold as T->infinity with T<=X^delta for each fixed delta satisfying
    alpha delta < (r_min-1)/(r_min+1).
Here r_min=min_i r_i. This criterion is statistical, not a pointwise upper bound on the original product.

## Proof: one joint lattice, mixed coordinate slopes

The multivariate probability generating measure of the named full parts factors as
    mu = h * (tensor_i sum_(a>=1) a^(-r_i) delta_(a^r_i)),
where convolution is componentwise multiplication. There is eta>0 with
    sum_d |h(d)| prod_i d_i^(alpha_i+eta) < infinity,
and the same sum with signed h(d) and exponent alpha_i equals H>0. Indeed multiply each p-local law by the k factors (delta_1 - p^(-r_i) delta_(p^r_i) on coordinate i). At p larger than the offset diameter only one site can contribute at positive valuation. The e=r_i term cancels to first order: its residual has an extra p^-1, the e>r_i terms cost O(p^(-(r_i+1)(1-alpha_i-eta))), and products of two first terms cost O(p^(-2+2 r_max eta)). Take eta small enough that every error exponent exceeds 1. At each of finitely many remaining primes only one valuation can grow unboundedly; the others are bounded by valuations of offset differences. This proves the absolute norm by multiplication. Positivity follows from the positive local factors and absolute convergence. The same proof works if a finite prime bank has its law restricted to prescribed residue marks.

For a fixed correction atom d, first analyze the independent carrier with u_i=c_i(L) log a_i, mass prod a_i^-r_i. Its i-th scalar exponential rate is b_i=(r_i-1)/c_i=alpha+lambda_i/L. For a positive cutoff v tending uniformly to infinity,
    sum_(u_i>v) a_i^-r_i ~ exp(-b_i v)/(r_i-1),
uniformly here by integral comparison of the convergent p-series; for any v>=0 the same expression is an upper bound up to a fixed constant.

Consider the first k-1 coordinates with sum U<= (1-epsilon)L. Summing the final coordinate over u_k>L-U+z, z>=0 fixed, gives uniformly
    e^(-alpha L-lambda_k) e^(-alpha z)/(r_k-1)
       * prod_(i<k) [a_i^-1 exp((lambda_k-lambda_i) u_i/L)].
Each harmonic measure c_i(L)/L sum a_i^-1 delta_(u_i/L), restricted to a compact interval in [0,1], converges weakly to Lebesgue measure (use the integral estimate sum_(a<=x)1/a=log x+O(1)). Thus its product, restricted to sum <=1-epsilon, tends to the claimed exponential simplex integral restricted to x_k>=epsilon. The last coordinate divided by L is 1-U/L+o(1) because the probability of excess >epsilon L tends to zero uniformly in the interior. The scalar log overshoot z multiplies only e^(-alpha z).

For the boundary band (1-epsilon)L<U<=L, the uniform p-series upper and product harmonic measure give O(epsilon+o(1)) times T^-alpha L^(k-1); all bounded lambda factors are harmless. For U>L, the first k-1 carriers alone have total tail O(e^-alpha L (1+L)^(k-2)), by induction with the same scalar-tail upper and harmonic sums. The k=1 case is the scalar estimate. This supplies a uniform whole-carrier upper bound at any cutoff v in [0,L], O(e^-alpha v (1+v)^(k-1)), and proves joint convergence by sending epsilon down to zero. The factor 1/(r_k-1) is asymptotic to 1/(alpha c_k), giving the displayed symmetric coefficient. Thresholds of the form L+z are covered by exactly the same proof.

Reinsert d: D_L=sum_i w_i(L) log d_i shifts the carrier threshold to L-D_L. For each fixed d this multiplies the leading term by prod d_i^alpha_i and changes the scaled shares by o(1). For D_L<=L the uniform upper bound just proved, divided by T^-alpha L^(k-1), is O(exp(alpha D_L)); for D_L>L bound by the entire finite carrier mass, using T^alpha<=exp(alpha D_L). For large L, exp(alpha D_L)<=prod d_i^(alpha_i+eta). The absolutely summable correction norm therefore gives dominated convergence, also for bounded joint tests. Restricting a prime mark before factoring multiplies H by the normalized tilted probability, and does not affect the remaining simplex or overshoot. This establishes uniformity on compact lambda sets (harmonic convergence is uniform for the equicontinuous bounded integrands).

## Mixed-order finite-box transfer

Adapt the all-r proof at the *named lattice level*. Mark root q_i(m)=prod_p p^floor(v_p(m)/r_i). With Z=X^(1/(r_min+1)), if prod_i q_i(n+a_i)>Z, either some prime p>Z appears in a root (union count O(X Z^(1-r_min)+X^(1/r_min))), or list prime factors with multiplicities and site names until their product b first exceeds Z. Then Z<b<=Z^2. The corresponding congruence modulus lcm(d_i^r_i) is >= b^r_min/C, with C depending only on offset differences, since pairwise gcd divides a fixed difference. Summing O(b^epsilon)(X/b^r_min+1) for Z<b<=Z^2 bounds the exceptional probability by O(X^(-(r_min-1)/(r_min+1)+epsilon)). Möbius differences on the distinct exponent chains 0,r_i,r_i+1,... expand any bounded test; for a fixed marked root product b the number of lifted tuples and absolute difference coefficients together are O(b^epsilon), because each positive root exponent has at most r_i possible lifts. Keep b<=Z, paying O(Z^(1+epsilon)/X) for CRT rounding; discard Haar tail by summing O(b^epsilon/b^r_min), and actual tail by the exceptional-start bound times the divisor estimate X^epsilon. This proves the mixed-vector TV bound with arbitrary fixed congruence registers. Relative to the new tail scale it vanishes under the displayed strict delta condition. Truncating finitely many p-adic mark depths first and then increasing them recovers any fixed-prime valuation observations.

## A concrete transition across exponents 2 and 3

Take r=(2,3), alpha=1/2, lambda=(0,log 2). The first power is 1; the second tends to 4/3. At the exact tie lambda=(0,0), the share of cubic height is uniform. Under the displayed moving offset its density becomes 2(log 2) 2^(-x), 0<=x<=1. Its mean is 1/log 2 - 1; its probability of being <=1/2 is 2-sqrt(2). The tail constant relative to the zero-tilt integral is 1/(2 log 2), not a jump from two active coordinates to one. For general distinct lambdas the integral is the divided difference sum_i exp(-lambda_i)/prod_(j!=i)(lambda_j-lambda_i), with confluent values at repeats (integrate recursively, or continuity). The common shift lambda_i->lambda_i+b multiplies I by e^-b but leaves the simplex law unchanged.

Numerical carrier replay (not a proof): independently sum a^-2 times the exact cubic over-threshold p-series, at L=4,8,12,16,20,24,28. Truncate each p-series at 2,000,000 using the integral-tail estimate; the ratio to the displayed moving asymptotic is 2.0708,1.5908,1.4040,1.3115,1.2537,1.2136,1.1845. The slow approach is the finite boundary-layer error (no small-L exact equality is claimed). The proportion of first-coordinate unnormalized height >=L/2 is .7822,.7219,.6937,.6761,.6616,.6516,.6439, trending toward 2-sqrt(2). This replay separates the moving carrier result from actual prime-adic correction.

## Three historical mechanisms

- [Critical moving Kummer weight window](https://github.com/eliottcassidy2000/math/commit/804357f31998d21e89db126af625b767b2e37fd7): the exponent difference must be scaled by the logarithmic height instead of classified by fixed regimes. Here its entire limiting response is a simplex integral.
- [Totient simplex all-order exponential recentering](https://github.com/eliottcassidy2000/math/commit/f980ce3504e08c7077acaa0af357c14c177fed1d): a common exponential-rate shift is paid by the total charge, while relative rates alter the internal conditional distribution. This is why adding the same lambda to every slot alters the count but not the geometry.
- [Erdős 975 joint short-divisor simplex](https://github.com/eliottcassidy2000/math/commit/ee96d6655c4dc391453398178aa7eeb0277c7fb6): product harmonic measures give the simplex, but shared local addresses determine its arithmetic constant. In this proof they remain marked until after the CRT comparison.

No worst-case bound for Erdos 367 or 935 is asserted.
