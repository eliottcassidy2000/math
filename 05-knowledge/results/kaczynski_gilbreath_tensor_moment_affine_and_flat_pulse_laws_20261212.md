# Gilbreath pulse deficits read the first marked tensor moment

2026-12-12. Complements the [fixed-weight erase-time spectrum](kaczynski_gilbreath_exact_fixed_weight_pulse_erase_spectrum_20261212.md) and the [one-/two-mark carry-free law](https://github.com/eliottcassidy2000/math/commit/13f811375d644714000f0f864d420bf58d01cfc6). This is an exact binary mark model inside a parity-zero run. It is not a claim of independent or affine marks in actual prime gaps.

Let W=2^m and identify each mark position i in a nonempty set S with its m-bit vector (least significant first). Let τ be the first zero XOR row and D=W−τ its deficit. For each coordinate mask h write μ_h=sum_(i in S) 1_{h is a submask of i} mod 2, the marked tensor moment on those bits. Then

    D = min{h>=0 : μ_h=1}.

Indeed the left Pascal read c_j has parity sum_(i in S) 1_{i submask j}. With j=W−1−h the indicator is product_(b in h)(1+i_b) over F2. Thus c_(W−1−h)=sum_(v submask h) μ_v. This transform is unit lower triangular in numerical mask order, so first nonzero indices agree. Recall τ=1+last nonzero c_j.

**Two arbitrary marks.** If S={a,b}, the least differing coordinate has bit weight 2^v2(a−b). On any smaller mask both positions have identical bits, while that singleton distinguishes them. Consequently τ=W−2^v2(a−b), an exact formula regardless of distance. For two uniformly sampled distinct marks the deficit 2^j has probability W/[2^(j+1)(W−1)], 0<=j<m.

## Affine marks: low-bit matroid basis

If S is an affine s-flat with direction U≤F2^m, a moment μ_h is odd iff the linear coordinate projection from U onto the support of h has full rank s and the all-ones target is consistent with the translate. If that happens, h contains a basis of s independent coordinate functionals; the moment of this smaller mask is also 1, since on exactly s independent coordinates all targets are consistent. Thus the first witness is precisely the lowest-weight basis of the coordinate matroid of U with weights 1,2,4,… . Greedily scan coordinates from the low end and retain each one that increases rank. If the chosen indices are b_1<…<b_s, then

    D = sum_i 2^b_i.

In particular it is independent of the affine translate. For a uniform affine s-flat the exact dyadic tail is

    Pr(D >= 2^j) = 1 − [ product_(i=0)^(s−1)(1−2^(i−j)) ]
                         / [ product_(i=0)^(s−1)(1−2^(i−m)) ],

where the numerator is interpreted as zero if j<s. To see this, sample an s×m iid fair matrix conditioned on full row rank; its row space is uniform. The earlier j columns span iff the last pivot is below j, which is equivalent to D<2^j; if the earlier columns span, the entire matrix does. For fixed s>=1, after m→infty, the dyadic tail is asymptotic to (2^s−1)2^(−j) as j→infty.

## Flat sampling at fixed weight has a different tail

For a uniform K-subset of W sites, the dyadic event D>=2^j is exactly that every fiber of the low-j coordinate projection contains an even number of marks. Indeed all low-j moments vanish iff the parity histogram on those fibers vanishes, by the same invertible Boolean zeta transform. Its exact probability is

    [z^K] (sum_(l even) binomial(2^(m−j),l) z^l)^(2^j)
       / binomial(2^m,K).

For fixed K=2s and j, letting m→infty gives the iid-bin formula (2s)!/(2^j)^(2s) times [z^(2s)] cosh(z)^(2^j). As j→infty its dominant assignments put exactly two marks in each of s distinct bins, so

    Pr(D>=2^j) ~ (2s−1)!! · 2^(−js).

The two-step limits are in the stated order; no continuum tail is presumed. At the same fixed weight K=2^s, affine marks have exponent 1 in the dyadic deficit, whereas arbitrary uniform marks have exponent 2^(s−1). Equal weight and identical one-bit marginals can therefore conceal a large difference in the actual erase-time law. What matters is early projected occupation parity, not density alone.
