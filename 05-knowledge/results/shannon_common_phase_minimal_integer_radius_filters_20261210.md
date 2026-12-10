# Minimal same-parity size menus for exact common-phase Fourier filters

This refines [the fixed-size quartic filter](gauss_common_phase_quartic_filter_20261210.md) and the subsequent randomized size constructions. It concerns exchangeable random layers on a shared h-slot phase, with a fixed size parity but arbitrary probabilities on the allowed sizes. It is not the deterministic-size question or a tournament-spectrum proof.

Let n be the random layer size, and X=h−2n. Conditional on n the subset is uniform. A filter kills degrees 1 through D when its expectation against each character of those weights is zero. For D<h this is equivalent to matching the first D moments of the sum of h fair signs. Indeed the degree-k eigenvalue is the mean of e_k(signs)/binom(h,k), a polynomial in X with leading coefficient 1/(h)_k; this follows from Newton identities or the product of (1+sign_i v). These polynomials are triangular. Conditioning the reference cube on either parity does not change moments of degree <h, since only the full-support character distinguishes the parity classes.

**Exact minimum numbers of sizes.** Let h=4m² with m even and v_2(m)=1 or 2 (so v_2(h)=4 or 6). Killing through degree 3, 5, or 7 takes respectively **2, 5, or 7 sizes** at minimum, even when allowed to choose either parity for the layer. Killing through degree 9 takes exactly **9 sizes** in the even-size sector; if v_2(h)=6, nine is optimal in either parity. All the upper bounds use positive rational weights. The lower bounds apply even to signed weights and do not assume a symmetric menu.

## Integer-lattice obstruction to small support

Let μ_j=E X^j for the reference sum of h signs. Odd moments vanish, and
    μ_2=h,
    μ_4=h(3h−2),
    μ_6=h(15h²−30h+16),
    μ_8=h(105h³−420h²+588h−272).
For v=v_2(h) equal to 4 or 6, their valuations are respectively v, v+1, v+4, v+4. These moments follow by choosing coordinates occurring an even number of times in the expansion.

A menu supported on at most 2k nodes admits a monic annihilator f of degree 2k with those roots, padded by repeats on the same lattice if needed. Exactness forces E f(X)=0 under the reference law. Write e_j for the elementary symmetric functions of the roots; only
    μ_(2k)+e_2 μ_(2k−2)+...+e_(2k)
remains.

For the even-size sector all roots are 0 modulo 4. Thus v_2(e_(2a))≥4a. For degrees 4, 6, and 8, the top moment is the unique term of smallest valuation: respectively v+1≤7, v+4≤10, v+4≤10, while the absolute term has valuation at least 8, 12, 16 respectively and all mixed terms are higher. This rules out up to 4, 6, and 8 nodes respectively.

For odd layer sizes all roots are 2 modulo 4. The constant product has valuation exactly 2k. At degrees 4 and 6 it is strictly below every other term (at degree 6 use v_2(e_2)≥2, v_2(e_4)≥4 and μ_6 of valuation v+4). At degree 8 when v=6, the constant term has valuation 8, again strictly below all others. This rules out the same small supports on that sector in the stated cases. Finally one size cannot match both zero mean and positive variance, and ±√h achieves cancellation through degree 3.

## Explicit physical mixtures

At even m all X=j√h for j=0,±1,±2,±3,±4 lie in the allowed even-layer residue class. Use U=X²/h and choose a radius j² with weight p_j, splitting it evenly across ±j√h when j>0. The known five-size construction is the choice on U=0,1,4 with weights
    (1−1/h)/2,  1/3+2/(3h),  (1−1/h)/6.
It matches E U=1 and E U²=3−2/h.

For seven sizes use U=0,1,4,9. Solve through the cubic moment 15−30/h+16/h²:
    p_3=(1−5/h+4/h²)/90,
    p_2=(3+5/h−8/h²)/30,
    p_1=1−4p_2−9p_3,
    p_0=3p_2+8p_3.
All are positive for h≥16. For this rule E U⁴=99−322/h+224/h², versus the true 105−420/h+588/h²−272/h³. Consequently its first surviving degree is eight, with eigenvalue asymptotic to −6h^−4.

For nine sizes add U=16. Write
    δ=(6−98/h+364/h²−272/h³)/20160.
This is positive for h≥16. Give U=16 weight δ, and subtract δ times (−35,56,−28,8) from the preceding weights on U=0,1,4,9. The four integers are the cubic Lagrange interpolation coefficients evaluated at 16, so the first three moments and normalization stay unchanged. The gain in the fourth moment is δ·16·15·12·7, exactly the missing amount. All weights remain positive: the only decreases are in p_1 and p_3, and for h≥16, δ<(6+364/256)/20160, p_1>0.48, p_3>0.007, which is more than enough. The radius 4√h is at most h. Here E U⁵=939−6050/h+13272/h²−8160/h³, versus a reference tending to 945. Thus the degree-ten eigenvalue is asymptotic to −6h^−5 and is nonzero for h≥64. At h=16 the parity companion relations can cause further finite cancellations.

## A different infinite lattice supports the three-node Gaussian rule

Outside the square-board family, three sizes can kill through degree 5, but only on a specific lattice. For h≥6 the unique degree-three monic annihilator for a three-node rule exact to degree 5 must be orthogonal through degree two. The moment form is positive definite on degree ≤2, and the monic cubic is X³−(3h−2)X. Its three roots must be 0 and ±a, a²=3h−2. They are in one parity sector exactly when a is a multiple of four; giving the two outer nodes total weight h/a² matches all moments through five. Fewer than three nodes are impossible by taking the squared annihilator of degree at most four. Thus h=(a²+2)/3 for multiples of four not divisible by three gives an infinite sharp three-size series, in the odd-size sector. This explains why the two-adic obstruction is a property of the physical board, not of Gaussian quadrature in the abstract.

## Exact controls

Exact binomial-coefficient character sums on h=16,64,144,576,1600,3136 confirm cancellation through seven and nine for the displayed menus and the first negative surviving coefficients stated for h≥64. No asymptotic approximation was used to choose the weights.
