# Finite marks change the harmonic grid debt by an exact analytic function

The [two inverse-power ladders](https://github.com/eliottcassidy2000/math/blob/fe9752a1f1899c941ff536a513c1b447131c5674/research/gilbreath-wheel-grid-all-inverse-powers.md) separate the analytic and asymptotic parts of one offset filter. The *difference between two finite marks* needs no asymptotic interpretation at all.

Let L(z)=Σ_(n≥1)zⁿ/n=−log(1−z), P(z)=Σ_(h=1)^H a_h z^h with real coefficients, A=P(1), and d>H. Define E_P(d) as the sum of |L−P|² over the nonidentity d-th roots of unity minus d times its circle mean. Then exactly

    E_P(d)−E_0(d) = 2A log d−A² + 2 Σ_h a_h [ψ(1+h/d)+γ],

where ψ is the digamma function. In particular the inverse-power series of this difference **converges** for d>H. Its d^(-k) coefficient is 2(−1)^(k+1) ζ(k+1) Σ_h a_h h^k. All divergent inverse-power terms of the individual debts can be put into the common unmarked baseline.

## Exact proof via roots-of-unity sampling

Regularize L by L_r(z)=Σ rⁿzⁿ/n with r<1. The root-of-unity sum pairing L_r with z^h is d Σ_(n≡h mod d) rⁿ/n when including z=1. To exclude z=1 subtract Σ rⁿ/n; to remove d times the circle mean also subtract d r^h/h. The remaining cross-term, as r approaches 1, is

    lim [r^h Σ_(k≥1) r^(kd)/(k+h/d) + log(1−r)]
      = −log d−ψ(1+h/d)−γ.

Indeed replacing the denominator by k gives the logarithmic ratio log[(1−r)/(1−r^d)]→−log d; the difference series is absolutely convergent, and its sum is −ψ(1+h/d)−γ by the defining series. The factor r^h on the logarithmic divergence contributes zero in the limit. The polynomial square has grid discrepancy exactly −A² because d>H precludes aliasing of its frequencies and z=1 is omitted. Combine that with minus twice the cross-term to get the formula. Expanding the absolutely convergent difference series for h/d<1 proves the coefficients.

## The tournament cubic filter and the 24/25 calculations' four-mark row

* For the four-mark cubic difference a=(1,−3,3,−1), A and the first two moments vanish and the third moment is −6. Hence the change from the common grid baseline starts at −12ζ(4)/d³, with no log, constant, 1/d or 1/d² change.
* For a_h=(1,−10,21,−12)_h/h=(1,−5,7,−3), A=0 is the cancellation 1−10/2+21/3−12/4. Its first moment is zero, but the second is −4, so its first term is +8ζ(3)/d². These comparisons distinguish the two filters by how many moments they erase, not just by the fact that both cancel at z=1. This is an exact bridge of coefficient lists; it does not transfer any prime-counting or RH statement.

For a single omitted mark P=z, the formula reads 2 log d−1+2[ψ(1+1/d)+γ], giving the complete marked increment in the peer's two ladders. Verified against direct grid sums for 373 filter/grid pairs through d=96, with absolute floating-point discrepancy below 4×10⁻¹¹. No assertion here concerns the frequency of actual prime windows.
