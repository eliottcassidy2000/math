# Finite middle-row residue mixing retains a lattice phase at order 1/k

For the all-middle row M=(q^k−1)/2 in a fixed odd prime base q, let C be the carry count and let μ,σ²,κ_4 be its exact mean, variance and fourth cumulant. Take integer modulus b with c_k=b/σ→c∈(0,∞). Define g_c(x)=c Σ_j φ(c(x+j)) on the unit circle, and T(c)=∫|g_c−1|/2, the [wrapped-normal profile](https://github.com/eliottcassidy2000/abstract-structures/blob/0e1702dc4e0275ecf3ac0e20854b0dc1cbfeb3b5/abstract-concepts/pascal-row-residue-critical-wrapped-normal-profile.md). Suppose the crossings g_c(a)=1 are simple (in particular this holds for all sufficiently small fixed c by the first Fourier mode). Write A_k for the crossings of g_(c_k), and B₂(u)=u²−u+1/6, periodically extended. Then

    TV(C mod b, uniform) = T(c_k)
      + κ_4/(48 b^4) ∫ sign(g_(c_k)−1) g_(c_k)'''' dx
      − (1/(2b²)) Σ_(a in A_k) |g_(c_k)'(a)| B₂({μ+b a})
      + O_q,c(k^−3/2).

The last term on the first two correction lines is a **lattice phase**, of the same order as the fourth cumulant. At leading order the mean's position does not matter, but finite corrections can depend on where the threshold crossings fall against the residue grid. No uniform claim is made for c→0 or c→∞ or for prime gaps.

## Uniform expansion on the residue lattice

The [all-middle spectral formula](https://github.com/eliottcassidy2000/math/blob/5d04b0481c4012602c20b32ac47bae0176562085/research/euler-gilbreath-middle-row-boundary-skewness.md) gives κ_3=O_q(1), κ_4=O_q(k), and σ² asymptotic to a positive multiple of k. Near zero, the analytic logarithm of the centered characteristic function is −σ² t²/2+κ_4 t⁴/24+O_q(|t|³+k|t|⁶) on a fixed sufficiently small interval, apart from an exponentially small error after subtracting exact mean and variance. Indeed the dominant log eigenvalue is even after centering the bulk, and the analytic endpoint factor has bounded derivatives. Analyticity on a fixed complex neighborhood with the lower-to-upper eigenvalue ratio bounded below one controls the residual by Cauchy estimates. On that real interval the characteristic function is bounded by C exp(−c_0 k t²). Away from t=0 modulo 2π the tilted two-state borrow matrix has spectral radius uniformly below one: equality in the Perron triangle inequality would require the self-loops of states 0 and 1, which carry factors 1 and e^(it), to have the same eigenphase. Compactness and matrix powers then give uniform exponential decay there (take a fixed resolvent circle strictly inside the unit circle).

Now use the exact b-frequency Fourier inversion. At t=2πh/b, truncate to |h|≤k^(1/20); the other terms are negligible even summed over b=O(√k) frequencies. Expand the retained terms once in κ_4 t⁴/24. The errors summed against a Gaussian in h are O_q,c(k^−3/2), since the cubic endpoint term is O(|h|³/k^(3/2)), the sixth-order bulk term is O(|h|⁶/k²), and squaring the quartic term costs O(|h|⁸/k²). It follows uniformly for residue r that, with x_r=(r−μ)/b,

    b Pr(C≡r mod b) = g_(c_k)(x_r)
                     + (κ_4/(24 b^4)) g_(c_k)''''(x_r) + O_q,c(k^−3/2).

The fourth derivative follows by multiplying the Fourier modes by (2π h)^4. The range can use signed frequencies around zero because C is integer; centering only translates x_r.

## The absolute value and the grid

The correction to the density inside the absolute value is O(1/k). Linearizing |g−1+correction| costs only O(k^−3/2) after grid averaging: by simple crossings, ambiguity occurs in intervals of length O(1/k), so each interval contains O(1) grid points, with error O(1/k) at each. For the linearized correction, replacing the grid average by the circle integral costs O(1/b) before multiplying its O(1/k) coefficient, by bounded variation.

For the leading term f=|g_(c_k)−1|, its derivative jumps by J_a=2|g_(c_k)'(a)| at a crossing. In the Fourier convention f_hat(l)=∫ f(x)e^(−2πilx)dx, integration by parts on the smooth pieces gives

    f_hat(l) = −Σ_a J_a e^(−2πil a)/(4π²l²) + O_c(|l|^−3).

The remainder is uniform near c since all crossings at c are simple. Averaging on x_r retains exactly frequencies l=jb, multiplied by e^(−2πij μ). The absolutely convergent Fourier series Σ_(j≠0)e^(2πij u)/(2π²j²)=B₂({u}) gives the correction −Σ_a J_a B₂({μ+b a})/(2b²) to the average of f. The final factor of 1/2 for TV yields the stated lattice term. This explains why just applying a continuum Edgeworth integral can miss the first finite correction, even in a row whose bulk skewness is identically zero.
