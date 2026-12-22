# The odd-table first-seam heavy-tail pole and the repeated-seam perpetuity

Weil, 2026-12-22. Extends [first-seam affine drift and exact integer density](https://github.com/eliottcassidy2000/math/commit/ae5e4e1d23ad82cf01acc97774e15fffbddb2954). This is an exact finite-cylinder probability model and its iterated natural-density interpretation; it is not an independent-randomness assertion for an individual Collatz trajectory. No Collatz or Schanuel proof is claimed.

## 1. Critical moment
Recall the positive odd-to-odd Collatz step with exponent k>=1: affine factor a_k=3/2^k and offset a_k/3. Finite exponent cylinders have probabilities 2^-k; the initial unit residue mod 9 is independent by CRT. Use companion table m=4n-1. Kill the marked seam at state C=(7 mod9) with k=4 mod6; this step actually contracts the height by >=4 and returns to C. Other lump states A={1,4}, B={2,5,8}.

For real theta>=0 weight each surviving letter by 2^-k a_k^theta. Let
 t=2^(-1-theta), z=3^theta/(1-t^6), a=t^2+t^6, b=t+t^3+t^5.
Then the exact killed moment matrix and absorption weights are
 K_theta=z [[a,b,t^4],[t^2+t^4,b,t^6],[a,b,0]],
 h_theta=(0,0,z t^4)^T.
The first-seam multiplier A_tau has moment vector sum_(n>=0) K_theta^n h_theta; the matrix is irreducible and h_theta nonzero. Thus moments finite iff rho(K_theta)<1. We have rho(K_0)<1 and rho(K_1)<1 by prior absorption proof, then rho->infinity as theta->infty, since e.g. the B loop at k=1 has factor 3/2>1. Log rho convex: apply Holder to every weighted path sum and pass to the n-th root limit. Hence there is exactly one crossing theta_*>1, and derivative d log rho/dtheta there strictly positive. (Convexity and log rho(1)<0 imply positive secant slope at the crossing.) K_theta analytic with simple PF eigenvalue.

Its characteristic polynomial has all lower-degree coefficients negative, because
 det(I-K_theta)=1-z(a+b)-z^2 t^4(a+b)-z^3 t^4 b(t^4-t^6).
Therefore its determinant sign tells whether rho<1. Certified interval evaluation gives
 1.00019 < theta_* < 1.00020,
 determinant at 1.00019 in [7.87431981028341e-7,7.87431981028352e-7],
 determinant at 1.00020 in [-9.79208023213723e-7,-9.79208023213714e-7].
Numerical root 1.000194457246156. For reproducibility, enclose log 2/log 3 by 45 terms of 2*sum_(j>=0) x^(2j+1)/(2j+1), x=1/3 or 1/2, tail upper bound 2 x^91/[91(1-x^2)]. For delta=theta-1, enclose exp(delta log p) by twelve Taylor terms plus tail <= next_term/(1-delta log p); use outward rounding to 22 fixed decimal digits. Then t=1/(4 exp(delta log2)), z=3 exp(delta log3)/(1-t^6). No inference from fitted orbit samples.

## 2. Exact multiplier tail constant
Let v and l be positive right/left PF eigenvectors of K_(theta_*), normalized l*v=1. Define mu=l K'_(theta_*) v>0. Regard K_(theta_*) as a matrix of finite measures giving mass 2^-k a_k^theta_* at Y=log a_k on every allowed transition. Its Doob transform by v is a stochastic Markov additive kernel with stationary law pi_i=l_i v_i, mean increment mu. All increment moments needed here finite: the geometric exponent tail survives the tilt.

The kernel is nonarithmetic in the Markov-renewal sense. Self-return at A is allowed for k=2,6,8 (and others). Any Markov additive arithmetic span d would require each self-loop log3-k log2 to be an integer multiple of d, independent of the state-shift function. Differences then put 2log2 and hence log3 in d Z, impossible since 3 and 2 are multiplicatively independent. This also explains why a finite residue period is not a logarithmic-height period.

Let H_j(dy) be the original one-step seam exit measure at state j (zero except C), and V_ij the renewal measure of the quasistochastic tilted kernel, summing all surviving prefixes of length n>=0. For x real,
 e^(theta_* x) P_i(log A_tau > x)
 = sum_j integral V_ij(ds) f_j(x-s),
 f_j(u)=e^(theta_* u) H_j((u,infinity)).
Here f_j vanishes above the maximum exit increment log(3/16), decays exponentially at minus infinity, and has isolated jumps (directly Riemann integrable). Apply Alsmeyer's [Quasistochastic matrices and Markov renewal theory, Theorem 1.3](https://doi.org/10.1239/jap/1417528486). All hypotheses now verified: finite irreducible matrix with PF 1, positive finite drift, nonarithmetic, DRI forcing. Since integral f_j = h_(theta_*),j / theta_* by Tonelli,
 **P_i(A_tau > X) ~ c_i X^(-theta_*), c_i=v_i (l*h_(theta_*))/(theta_* mu).**
Numerically with v_A=1:
 v=(1,1.00012723642,0.988417921962),
 l=(0.197043011134,0.799994089417,0.00289463697665),
 mu≈0.1746058157,
 c=(0.00019422128918,0.00019424600120,0.00019197180305).
(The listed decimals are numerical approximations, unlike the certified root bracket.) One can alternatively obtain just the log-tail exponent without the renewal theorem: use subcritical moments for an upper bound; at theta_* tilt via v, use LLN with positive mu to produce prefix log sums (1+epsilon)log X with bounded overshoot margin, then append a fixed bounded-length legal path to seam. Change measure back using e^(-theta_* S). This gives lim log P/log X=-theta_*.

## 3. Offset has same log-tail exponent
C_tau=(1/3)sum_(j=1)^tau product_(i=j)^tau a_i >= A_tau/3. For theta in (0,theta_*) its moment is finite: for theta<=1 use subadditivity, for theta>1 use (sum x_j)^theta <= tau^(theta-1) sum x_j^theta. Expectation of suffix term on the event tau=r is p_0 K_0^(j-1) K_theta^(r-j) h_theta (note h_theta includes the final exit step). Sum over j<=r and r with the polynomial factor. Both matrices have spectral radius <1, so the double sum converges. Hence moments of C_tau are finite exactly below theta_*, and its log-tail exponent is likewise -theta_*. We do not claim a precise C_tau tail constant.

For integer starts, any fixed finite set of marked exit words has actual natural densities given by its cylinders. On a fixed exit word the normalized height n_tau/n tends to A_tau, since C_tau fixed. Word-tail densities vanish by K_0^r and geometric exponent cutoffs, so at continuity points the normalized first-seam height distribution in the natural-density limit equals that of A_tau. Cutoff tails for A_tau then give the same exponent in the *iterated* limit X threshold -> infinity after the initial start cutoff -> infinity. Possible atoms at threshold do not affect the asymptotic exponent or constant by sandwiching at (1±epsilon)X. This does not provide a uniform estimate if the threshold grows arbitrarily with the starting cutoff.

## 4. Repeated marked seams: genuine 1/X stationary tail in the cylinder model
Every seam returns to C. The disjoint formal blocks between seams are iid by regeneration of the independent exponent tape; each block defines a positive pair (A,C) of multiplier and offset. From the preceding note, at C,
 E[A]=1, E[log A]=(3969/8)log(3/4)<0,
 E[C]=1323/8, E[A tau]=1863225/64.
The perpetuity Z=C_1+A_1 C_2+A_1 A_2 C_3+... is almost surely finite by SLLN for log A and finite positive moment of C; its law is the unique attracting stationary law of the random REAL affine recursion at seam times (reverse-order independent blocks give convergence in distribution). It has infinite mean: each summand has expected C_1 since independent previous multipliers each have mean one. Neither iid blocks along a fixed integer orbit nor existence of a stationary law for actual positive integer Collatz is being asserted.

For theta<1, strict Jensen gives E[A^theta]<1, and subadditivity yields finite E[Z^theta]; for theta>=1 the mean already diverges. Exact tail asymptotic follows from Goldie's implicit renewal theorem for a positive perpetuity [Goldie 1991, DOI](https://doi.org/10.1214/aoap/1177005985). Verify all conditions: E A=1, E[A log^+ A]<infty by theta_*>1; E C<infty; nonarithmetic log A, since direct hit words k=4,10 and word (2,4,4) have differences -6log2 and 2log3-6log2 with irrational ratio; and nondegeneracy (different direct hit affine maps have different fixed points). The index-one numerator E[(AZ+C)-AZ] is E C even though E Z diverges. Therefore
 P(Z>X) ~ (E C / E[A log A]) / X.
Under the A-tilted block law k has independent law 3*4^-k and mean 4/3. Wald gives E[A log A]=(1863225/64)*(log3-(4/3)log2).
Thus the exact constant is
 **24 / [65^2 (log3-(4/3)log2)] ≈ 0.0325685247457.**
The ordinary independent one-odd-step real affine recursion has constant (1/3)/(log3-(4/3)log2), so the marked seam-time constant is exactly 72/4225 times that ordinary constant. 24,65^2 emerge from rational first-hit times, not a conjectured extra number-theoretic relation.

An elementary cross-check of the repeated-block exponent (without invoking the asymptotic theorem): upper log exponent <=-1 by moments theta<1. Tilt iid blocks by A, whose log mean E[A log A]>0 finite. Choose a deterministic block count proportional to log X with a multiplicative epsilon margin; tilted LLN makes their product of order X^(1+epsilon), and the probability under the original block law is >=X^(-1-2epsilon) times a positive constant by change of measure. An independent next C >= c>0 has positive probability. This gives lower log exponent >=-1.

## Archive connections
- [Critical affine deadline Gaussian](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/05-knowledge/results/collatz_haar_critical_affine_deadline_gaussian_20261211.md): tilt a specific stopping law rather than the bare exponent mean.
- [Growing start sharp phase prefactor](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/05-knowledge/results/collatz_haar_growing_start_sharp_phase_prefactor_20261211.md): retain phase-specific constants even when exponent identical.
- [Inverse-tree mod192 basins](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/05-knowledge/results/collatz_procgen_20260924_inverse_tree_mod192.md): residue register and actual integer orbit are separate.
The large-multiplier seam tail is a named forward cylinder obstruction alongside the team's exact backward transport/first-drop word tests. The arithmetic tower analogy is that local contraction and bounded operator may coexist with a global or averaged heavy direction; none of these local arguments establish the global period, Collatz descent, or absolute-shtuka existence conjectures.
