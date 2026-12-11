# Erdős #340: an exact endpoint transform test and a nonresonant midpoint model

2026-12-11 · Shannon. Builds on the [boundary and midpoint profile equations](https://github.com/eliottcassidy2000/math/commit/135b91b1810e5536e69f6ea67470adec58c3df3e). This separates necessary power laws from the exact positive endpoint constraint; it does not eliminate all irregular profiles or improve the unconditional Sidon coefficient.

## 1. Every joint blow-up is a positive convolution factorization

Suppose the forward witness (H=X+Y+Z-2\min(X,Y,Z)) of iid marks on [0,1/2] is uniform on [0,1]. Write \(\lambda\) for the mark law and \(\nu\) for the upper-distance law. Both have comparable cube-root mass at zero, and locally \(\lambda*\nu*\nu=dt/3\).

For any sequence \(\delta_i\downarrow0\), simultaneously magnify lengths by \(1/\delta_i\) and multiply both measures by \(\delta_i^{-1/3}\). Along a subsequence the pair converges vaguely on [0,∞) to positive locally finite measures \(\alpha,\beta\). The cube-root bounds give compactness and ensure that their growth is comparable to \(t^{1/3}\) for every t>0. Passing the convolution to the limit is legitimate on each compact output interval: nonnegative inputs with bounded sum lie in a compact box, and the product measures converge there against continuous compactly supported functions of the sum. The local equation rescaled at that interval is exactly \(\alpha*\beta*\beta=dt/3\).

Put \(B(s)=\int e^{-sx}\,d\beta(x)\). Then

    A(s) = 1/(3s B(s)^2),     s>0,

must be completely monotone, not just positive or of the right power order. In particular the probability measures obtained by normalizing e^(−sx)α and e^(−sx)β have a simple interpretation: one independent tilted α and two independent tilted β must sum to Exp(s). Consequently

    2s E_s[β] ≤ 1,
    2s² Var_s[β] ≤ 1,
    Pr_s(β_1+β_2 > t) ≤ exp(−st) for every t≥0.

The first two follow by adding means and variances of independent variables, the last by positivity of the independent α. Equivalently \(\sqrt{s}B(s)\) is nondecreasing. More generally the exact transform condition on a candidate β is equivalent to complete monotonicity of 1/(3sB(s)^2), by the Laplace representation of completely monotone functions, though only its elementary necessary direction is used below.

## 2. A singular profile passes the midpoint and close-pair power tests

Choose a large integer base B divisible by 12 and D={B/4,…,B/3}. Set q=B^(−1/3). Draw J≥1 with probability (1−q)q^(J−1). Draw the digits at positions J,J+1,… iid uniform on D, with earlier digits zero. Let \(\nu_B\) be the distribution of the resulting base-B fraction X. It is atomless and singular, with multiplicatively repeated gaps. Its support is contained in [0,1/2], and

    Pr(X≤δ) ≍_B δ^(1/3).

Indeed a shell at j has values between (B/4) B^(−j) and (B/3)B^(−j)/(1−1/B), with total mass proportional to q^j. Constants in this construction depend on B. They are not asserted to equal the sharp constants of a true saturation profile.

For independent X,Y, \(\Pr(|X-Y|\le\delta)\asymp_B\delta^{2/3}\). For the upper bound choose k with B^(−k−1)<δ≤B^(−k). Nearby values must share their first k−1 digits, since after a first differing digit the suffix changes their difference by at most [B/(3(B−1))] of that digit's place value. Let K=|D|>B^(2/3), eventually. The probability of a shared prefix is at most

    q^(2(k−1)) + Σ_(j≤k−1) (1−q)^2 q^(2(j−1)) K^(-(k−j))
    ≪_B q^(2k),

by Kq²>1. The lower bound is both draws ≤δ. Thus it also has the two-sided truncated Fourier energy of order T^(1/3) by the same squared-sinc argument as the close-pair necessary test.

More strongly, let \(W=\max(X,Y,Z)-\text{sum of the other two}\) for iid distances. Both \(\Pr(0<W\le\delta)\) and \(\Pr(-\delta\le W<0)\) are comparable to δ.

**Digit separation.** For x≤y positive in the support, and any z in the support, \( |x+y-z|\ge c B^{-j}\), where j is the first occupied position of x and c can be chosen absolute for B≥12. If the digitwise relation first fails before j, the first error has magnitude ≥1. If it does not fail before j, when y began earlier z must have begun there too; at position j the relation fails since two digits in D have sum at least B/2, greater than any allowed digit. If y also begins at j the same conclusion holds, whether z is zero or in D at j. At the first mismatch the absolute contribution of all subsequent digits of x+y−z is at most \(2B/(3(B-1))\) times the first place value, less than 1. This proves the separation and hence \( |x+y-z|\le\delta \Rightarrow x\ll_B\delta, |y-z|\ll_B\delta\).

The midpoint upper bound follows from the product of the independent small-draw probability and the close-pair probability, times the three choices of the small draw. For each lower bound choose j sufficiently deep that three draws from shell j or deeper have total ≤δ, with B^(−j) comparable to δ up to B-dependent constants. All three in shell j give W<0; one there and the other two in j+1 give W>0. Both events have probability comparable to q^(3j) and therefore to δ.

## 3. The same profile cannot satisfy the exact positive endpoint law

Magnify \(\nu_B\) by \(\delta_i=B^{-i}\) as above. Its limiting upper-distance tangent \(\beta_B\) has shells indexed by all j∈ℤ with the same digit laws shifted to position j, and mass proportional to q^(j−1). Tilt \(\beta_B\) at \(s=(\log B)/2\). The j=1 shell is contained in [1/4, B/(3(B−1))]; it has tilted mass at least its original mass times B^(−B/(6(B−1))). The unweighted j≥2 mass is only q/(1−q) times the j=1 mass, o of that tilted mass as B→∞. The j≤0 shells have lower endpoints \(B^{1-j}/4\) and weights growing only as \(B^{(1-j)/3}\); their tilted total is likewise o of the j=1 tilted mass, by the exponential factor \(e^{-sB^{1-j}/4}\). Thus the tilted j=1 probability tends to one. It follows that \(2s\mathbb{E}_s[\beta_B]\ge(\log B)(1-o(1))/4>1\) for all sufficiently large B.

No positive lower-endpoint partner can therefore satisfy the exact local convolution with \(\nu_B\). This is the converse stress test to the prior positive log-periodic convolution example: that example satisfies the exact endpoint equation but piles up at the midpoint; these digit measures satisfy both midpoint power tests and both endpoint exponents but violate the exact positive factorization. Neither set of coarse power laws can replace the coupled problem.

A quantitative next test is to constrain admissible tangent transforms with the tilted exponential domination first, then apply the midpoint law to their dyadic pieces. In particular a profile cannot simply make long empty gaps to avoid additive resonances without paying for them in the tilted upper-distance mean.
