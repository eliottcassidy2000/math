# Strict Plasma ternary certificate slack buys a larger reference bias and continuation range

2026-12-25. Source: read [ternary digit induction L180–630](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/stopping_times_rates.tex#L180-L630) and [adjacent-block comparison L831–1040](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/stopping_times_rates.tex#L831-L1040) in the pinned public source. Follow-up to [diagonal escort obstruction](https://github.com/eliottcassidy2000/each-problem/commit/42ef1d0631a28ae99fa91d92e47b673cb64b346f). This is a small rigorous improvement using the source's already verified finite certificate, not an independent rerun of its enormous three-prime convolution.

Let λ=log_3 2, r₀=71/59, a₀=2/r₀−1=47/71, D=3^14. Set
    r₁=r₀−1/50000=3549941/2950000,
    a₁=2/r₁−1=2350059/3549941,
    c₁=0.19225, ε=2·10^−11.
For every reference bias β∈[λ,λ+ε], the same ternary digit induction proves
    ||f*Y_a(β)||₂≤3^[15(1/r₁−1/2)] ||f||_(r₁)
in probability norms on Z/3^a. The new a₁>47/71. In the source's one-high-residue upper bound and largest-atom upper bound, replace 47/142 by **d₁=2350059/7099882≈0.33099972647** (old 0.33098591549). The statement of uniformity otherwise stays unchanged. This note does not claim the downstream matching lower bound or all later rate theorems automatically improve.

## 1. Perturb the three-point inequality explicitly

The source proves ||f||_(r₀)^2 ≥ m²+0.1925 v² for nonnegative triples with population mean m and variance v². Normalize m=1 (zero mean is trivial), so x∈[0,3]. For 6/5≤r≤r₀,
    x^r log x ≤ (x−1)+5(x−1)^2.
For x≤1/2, the log term is nonpositive and 1−x≤4(x−1)^2. For 1/2≤x≤3 the second derivative of x^r log x is x^(r−2)[r(r−1)log x+2r−1]≤10 (use x^(r−2)≤2, r(r−1)<1, log x≤2, 2r−1<3). Taylor at x=1 proves the inequality. Interpret 0 log 0=0. Thus E f^r log f≤5v². Also 1≤Z=Ef^r≤3^(r−1)<4/3 using x^r≤3^(r−1)x. Differentiating,
    ∂_r Z^(2/r) = (2/r)Z^(2/r−1) E f^r log f − (2/r²)Z^(2/r)log Z ≤ (5/3)(4/3)·5 v² <12 v².
Hence ||f||_(r₁)^2≥1+(0.1925−12/50000)v²=1+0.19226 v²≥1+c₁v². Restore m by homogeneity.

## 2. Perturb the centered correlation inequality and bias

Let ν_β be the upper fifteen digits of the geometric gap residue Y₁₆(β), conditioned on its first digit being 2 (g₁ odd). The source gives exactly
    D^a₀ ||O(ν_λ)||_(q₀,count) <0.192001,
where q₀ satisfies 2/r₀+1/q₀=2 and O_h is the absolute Fourier combination of the three correlation entries C_h,C_(h+D),C_(h+2D). Decreasing r increases q, so the counting norm decreases. Since r₁>1, a₁−a₀<2/50000, log D<16, hence D^(a₁−a₀)<exp(0.00064)<1.00065. Also a₁<2/3, so D^a₁<3^(28/3)<40000.

For two positive geometric parameters p≤p', couple their waiting times by the same successive uniforms until the first success. The probability the waiting times differ is (p'−p)/p'. For ν's first conditioned gap, (g₁−1)/2 is geometric on nonnegative integers with success parameter β(2−β); subsequent 15 gaps are ordinary geometric β. The parameters are independent, including after conditioning on g₁ odd. Since λ>0.63, the first parameter is >0.86 and changes by ≤0.74(β−λ); the other fifteen mismatch probabilities each ≤(β−λ)/0.63. Union bound gives ≤25(β−λ). Pushforward cannot increase discrepancy, so ||ν_β−ν_λ||₁≤50(β−λ). Correlations have ℓ¹ difference ≤2||ν_β−ν_λ||₁ (convolution with unit mass twice). Taking the three complex sums and absolute values yields ||O_β−O_λ||₁≤100(β−λ). The finite certificate is therefore
    D^a₁ ||O_β||_(q₁,count)
       < 0.192001·1.00065+40000·100·2·10^−11
       =0.19220580065 < c₁.
The other first digit is still obtained by unit multiplication, because geometric memorylessness conditioned on parity holds for every β. Thus the same centered induction applies, with c₁ common to the centered and three-point inequalities. The base cases a≤15 are bounded by the new norm conversion constant. Every step of the induction uses only these two inequalities, so no new finite convolution or changed ternary partition is needed.

## 3. Density-dependent tilt and both group budgets

Keep all binary references exactly as in the source. For each ternary block with ρ=k_i/d_i>λ, choose β_i=min(ρ,λ+ε). Its word weight p_β(d,k)=β^k(1−β)^(d−k) is nondecreasing from λ to β_i since
    (1/d_i)∂_β log₂ p_β = (ρ−β)/(β(1−β)ln2).
The reversed gap law at this β_i still dominates the weighted fixed-count block modulo 3^k: missing leading zeros contribute a further factor (1−β_i)^j≤1. The support/order/separation hypotheses depend on actual block counts, not this reference weight. All log gains A_i therefore weakly increase relative to λ, and ternary replacement exponents become a₁ uniformly. In fact for ρ≥λ+η and η≥2ε, A_i gains at least 4ε(η−ε)d_i/ln2. No new charge on the other group: the source uses A once, half in each norm budget.

If h_i=d_i then α_i≥a₁ (binary exponent ≥4/5>a₁), so A_(i−1)+A_i+α_i h_i≥d₁(d_(i−1)+d_i)−1 using |d_i−d_(i−1)|≤1. If h_i<d_i, the source's binary lower bound is unchanged and log₂(4/3)>d₁. Thus every disjoint adjacent pair in EITHER grouping obeys the enlarged budget. The remaining smoothing, partial-width guards, Cauchy–Schwarz and restoration are unchanged. Carrying through the source proof gives the claimed high-cell and upper continuation-atom range with d₁. In particular this is not an extrapolation from diagonal collision rates: both operator and pair-budget inequalities were preserved.

The improvement is intentionally conservative (~1.38·10^−5 in d). The large-bias escort obstruction still matters: this only certifies a tiny open neighborhood, and cannot justify a reference near the squared-law density b≈0.864. A larger move warrants a new centered finite certificate, not a reweighting assumption.

Archive lenses: [fitted Pascal KL rate](https://github.com/eliottcassidy2000/math/blob/a495b1a3a73a98df038bbb111f88c73bb34bf7f3/05-knowledge/results/kaczynski_gram_split_cover_and_pascal_tied_scales_20261212.md#L45-L60), [source-conditioned cutoff](https://github.com/eliottcassidy2000/math/blob/6d39d533ac8c022c98596783a25b3aeb8a6065d1/05-knowledge/results/pinned_discrepancy_reset_tails_20261029/README.md), [window-dependent norm](https://github.com/eliottcassidy2000/math/blob/6d39d533ac8c022c98596783a25b3aeb8a6065d1/05-knowledge/results/grh_overnight_balance_20261209/README.md). Related [partial next-block width truncation](https://github.com/eliottcassidy2000/each-problem/commit/34f4eca6f47b1fe1dafcfed3109fe9e39d5a4f56) pays actual retained mass; the present change pays certificate slack. No proof of Collatz.