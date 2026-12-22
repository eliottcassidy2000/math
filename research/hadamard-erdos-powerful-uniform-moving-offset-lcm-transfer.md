# Uniform moving-offset powerful-part correlations: stop the LCM, not the product

The [critical-window mixed-order result](https://github.com/eliottcassidy2000/math/blob/dc0d5cda9ef3862ccba3cf70f44d914db8a8b19e/research/hadamard-erdos367-mixed-order-critical-window-simplex.md) and [neighbor attraction seam](https://github.com/eliottcassidy2000/math/blob/1eeffa2adabae56ad1b5c198d3373d8fe1c7ec56/research/hadamard-erdos-powerful-neighbor-attraction-prime-power-seam.md) gave fixed-offset density and tail laws. The seminar then optimized the CRT correlation over offsets. The missing step was whether the refined maxima can be seen in genuine finite integer boxes with growing offsets. Here is an unconditional transfer on a polynomial range. No pointwise Erdős #367/#935 upper bound is claimed.

## 1. Uniform joint total variation, with no offset loss

Fix k and r_i>=2, r0=min_i r_i, b=(r0-1)/(r0+1). Let n be uniform in [X,2X], with any integer offsets a_i (not necessarily distinct) such that 1<=n+a_i<=C X throughout the box. Then uniformly in those offsets, the joint law of B_(r_i)(n+a_i) and any fixed finite residue register differs from the p-adic Haar CRT law by
    O_(k,r_i,C,epsilon)(X^(-b+epsilon)).
In particular an arbitrarily large common factor of the offset differences costs no extra d-factor in TV.

Proof. q_i(m)=prod_p p^floor(v_p(m)/r_i) is the largest r_i-th-power divisor root. Retain the named sites, but truncate by L=lcm_i q_i, not by product_i q_i. The critical property: a tuple e_i of full-power divisors with L=lcm_i q_i(e_i) has congruence modulus lcm_i e_i divisible by L^r0. Indeed for each p one named site attaining the maximum root exponent pays at least r0 times that exponent. Incompatible tuples have probability zero in BOTH laws, and compatible tuples specify one class modulo their actual lcm. At fixed L the weighted number of tuples in the Möbius difference expansion is L^epsilon: each q_i divides L, for every positive root exponent there are at most r_i possible full exponents, and the absolute difference coefficient is <=2^(sum_i omega(e_i)). These are fixed powers of standard divisor bounds.

Let Z=X^(1/(r0+1)). For actual starts with lcm_i q_i(n+a_i)>Z, first discard any prime p>Z occurring in some root. A union over p^r_i divisibilities costs O(X Z^(1-r0)+X^(1/r0)) starts. Otherwise list the prime factors of the LCM with multiplicity, assigning each prime to one site attaining its largest root exponent. Stop when their product L' first exceeds Z, so Z<L'<=Z^2. The named site owners specify pairwise compatible or incompatible divisibility constraints at distinct primes: their combined modulus is at least (L')^r0. The number of owner assignments is <=k^omega(L'), not a product of arbitrary offset-difference factors. Therefore these exceptional starts cost
    O(sum_(Z<L'<=Z^2) (L')^epsilon (X/(L')^r0+1))
    =O(X Z^(1-r0+epsilon)+Z^(2+epsilon)).
 
Expand an arbitrary bounded joint test by adjacent Möbius differences along the exponent chains 0,r_i,r_i+1,... at each prime/site, exactly as in [Heraclitus's all-r argument](https://github.com/eliottcassidy2000/math/blob/e1cb0f886d54ac5bdf7303cd0aa5148960a9cbc4/research/heraclitus-erdos367-935-full-part-tail-Euler-constant-polylog-window.md). Keep only tuples with L<=Z. The per-tuple finite CRT versus Haar error is O(1/X), including any fixed residue register, so the retained absolute error is O(Z^(1+epsilon)/X). The omitted Haar expansion is O(sum_(L>Z) L^(epsilon-r0)). In the finite sample, an omitted tuple implies the exceptional LCM event just bounded; the total absolute coefficients at each start cost X^epsilon, since n+a_i<=CX and divisor bounds apply uniformly. Combine, absorb epsilon factors, and optimize. No bound on gcd(a_i-a_j) appears. This proof also covers duplicate shifts (the Haar law correctly preserves identical coordinates rather than treating them independently).

## 2. Uniform *relative* joint-tail law for two moving offsets

Let X1=B_r(n), X2=B_s(n+d), with d>=1, and write alpha_i=1-1/r_i, r_1=r,r_2=s. The positive joint constant is
    H(d)=prod_p (1-1/p)^2 J_(r,s)(p,v_p(d))
with J as in the seam theorem. Define a physical overlap height for each coordinate:
    D_i(d)=prod_(p^h||d, h>=r0) p^max(h,r_i).
If d is r0-free then D_i=1; if all shared exponents satisfy h>=max(r,s), then D_i<=d.

For some fixed eta>0 depending only on r,s, for any epsilon>0 and T,U>=1 the exact Haar law satisfies
    Pr(X1>T,X2>U)
      = H(d) T^(-alpha_1) U^(-alpha_2) / [(r-1)(s-1)]
        * {1+O_epsilon(d^epsilon [(D_1(d)/T)^eta+(D_2(d)/U)^eta])}.
The estimate is useful when the error tends to zero. In a finite box the additional RELATIVE error is
    O_epsilon( X^(-b+epsilon) T^alpha_1 U^alpha_2 / H(d)),
uniformly 1<=d<=CX. The marginals have their ordinary one-variable law, uniformly in the shift.

Proof. Factor the two-coordinate CRT measure by the two pure power carriers m_i^(-r_i) at m_i^r_i, using the finite signed factors (delta_1-p^-r_i delta_(p^r_i)). Let h_d be the residual signed measure. At primes p with v_p(d)<r0, the two full-power events are disjoint, so the local factor is the same as at offset 1. Its absolute coefficient norm at (alpha_1+eta,alpha_2) or (alpha_1,alpha_2+eta) after removing the carriers is 1+O(p^(-1-c)) for some c>0, by cancellation of the first rare power and choosing eta sufficiently small. Its critical signed mass is positive with an absolutely convergent product.

At the remaining primes, write h=v_p(d)>=r0. Compare the shifted local joint moment J_i(eta) to J_i(0)=J. The part with v_p(n+a_i)<=h gains at most p^(eta h). For v_p(n+a_i)>h the other valuation is exactly h. All subthreshold values in this part give no extra factor, while the geometric tail at v>=max(r_i,h+1) gains at most a constant times p^(eta max(r_i,h+1)). If h<r_i this already gives C p^(eta r_i). If h>=r_i and p>=3, improve the extra p^eta using the actual both-equal-h contribution as a denominator: J>= (1-2/p)p^-h f_r(h)f_s(h). The shifted high tail divided by this term is at most C p^(eta h) p^(-1/r_i+eta). Take eta<1/r_i. At p=2 the extra factor 2^eta can simply be absorbed into C. Thus J_i(eta)/J<=C p^(eta max(h,r_i)).

The absolute norm of the two signed removal factors contributes at most another constant per such prime compared to (1-1/p)^2. Since C^omega(d)=O_epsilon(d^epsilon), multiplication gives
    sum_z |h_d(z)| z_1^alpha_1 z_2^alpha_2 z_i^eta
       <= C_epsilon H(d) d^epsilon D_i(d)^eta.
This handles the overlap explicitly without dropping the named address.

In one coordinate, the pure carrier tail at threshold T/z has integral asymptotic with leading (T/z)^(-alpha_i)/(r_i-1) and relative error O(min(1,(z/T)^(1/r_i))) if z<=T. When z>T, its normalized tail and its difference from the leading constant are both bounded, so the same upper error O((z/T)^eta) holds globally. Multiply the two normalized scalar tail factors, use their boundedness, and sum the errors against the two residual norms above. The main signed critical mass is H(d). This proves the relative Haar estimate. Add the uniform TV bound of Section 1 to obtain the integer-box formula. The marginal proof uses only the individual pure carrier.

## 3. Consequences: the seminar's optimized correlations occur in actual integer boxes

H(d) is uniformly bounded below by a positive constant: J(p,h) is nondecreasing in h by the survival-layer formula
    Pr(v1>=a,v2>=c)=p^-max(a,c) if min(a,c)<=h, zero otherwise.
The nonnegative increments of each tilted weight expand J by these survival probabilities. Therefore H(d)>=H(1)>0.

In the square/square case D_1,D_2<=d. For any fixed 0<xi<tau<1/3, take T=U=X^tau and all 1<=d<=X^xi. The errors vanish uniformly. Hence the maximum of the **actual finite-box joint-tail ratio** over those offsets is (1+o(1)) times the maximum of the limiting ratios A_(2,2)(d) over exactly the same offsets. In particular the seminar's cubed-primorial logarithmic maximum, subsequent all-inverse-log corrections, and refined Euler correction carry over with only o(1) error in log of the maximum. For instance the leading log maximum is
    (xi log(3)/3 + o(1)) log X/log log X,
by [the seminar's exact square/square prime-package analysis](https://github.com/eliottcassidy2000/math/blob/6ecc001aa4a296bc5baf04c472bd58cbc7e8315f/research/heraclitus-erdos-square-square-exact-prime-package-threshold-and-Euler-correction.md).
This is a real sampled integer event, not just a double-limit or a prime-gap heuristic.

For arbitrary fixed r<=s, D_i<=d^(r_i/r) so a sufficient uniform range for all offsets d<=X^xi is
    xi < r(r-1)/[(r+1)(r+s-2)],
by choosing delta_i>xi*r_i/r and alpha_1 delta_1+alpha_2 delta_2<b. 
For high-overlap families with every prime exponent >=max(r,s), the actual occurrence range is wider. Write gamma=1-1/r-1/s. The both-equal-h term at p>=3 bounds J below by (1-2/p)p^(gamma h); at p=2 the one-continuing tails give the same exponent up to a fixed positive factor. Therefore H(d)>=C_epsilon d^(gamma-epsilon) (the per-prime constants are absorbed by d^epsilon). If log d=(xi+o(1))log X and d has these shared exponents, take T=U=X^(xi+u) for a small fixed u>0. The absolute finite-box error relative to the joint event now pays only xi+(alpha_1+alpha_2)u, because alpha_1+alpha_2-gamma=1. Thus it vanishes for any xi<b by choosing u small. This includes the mixed secondary-optimal primorial exponent packages found by Neményi, with the final dyadic height fill (all their named exponents are at least max(r,s)), not only the single-prime leading witness. The scope is asymptotic statistics for such chosen offsets.

## 4. Scope and archive connections

15,000 exact small overlap-ledger tests (including repeated shifts, large overlap and mixed orders) checked that lcm(full parts) is divisible by lcm(root parts)^r0. Of these, 6,826 had nontrivial root LCM, and 745 nontrivial bounded-prime cases checked a stopping prefix strictly between Z and Z^2. The proof is independent of those tests.

- [Record-chosen Gilbreath least-common-multiple vs primorial law](https://github.com/eliottcassidy2000/math/commit/5cf886041b1de27fe682641d671c6fada18f9073) distinguishes distinct labels from genuinely independent modulus cost. Here the product-root stop double-counts shared primes, while the maximum root depth is enough.
- [Session177 Euler-aware support and LCM closure](https://github.com/eliottcassidy2000/math/commit/4cfb0a356fdea28336f872e04f30b954a8893427) motivates using one compatible exponent ledger for an entire support rather than individually chosen congruences.
- [Shared Gilbreath carry surcharges at every precision](https://github.com/eliottcassidy2000/math/commit/67f0cd6a4458e6e1bed5a1952b52b14e414992e9) isolates the actual physical site at which extra depth is paid. Our D_i(d) is a one-coordinate overlap budget, not a global multiplication of all local heights.

The new uniform TV theorem and relative error transfer do not exclude zero-density exceptional starts, solve Erdős 367/935, or imply a statement on consecutive primes.
