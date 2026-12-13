# Rational Fourier peaks still oscillate on dyadic Lucas widths

Start with the [spectral rejection atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/repeated-lucas-shells-fourier-rejection-rate.md), the [two-peak Gaussian rule](https://github.com/eliottcassidy2000/math/commit/27ed5f988f701d703daa2f3431451e8187d81ffb), and the [rational-angle classification for pair tiles](https://github.com/eliottcassidy2000/math/blob/8d707f646468f67c65dc89badb35fa23b7fd8120/research/gilbreath-pair-tiles-rational-angle-prefactor-classification.md). The last proof gives an interval of leading constants across all integer widths when the peak angle is rational but its value's phase irrational. The powers-of-two subsequence that a literal full Lucas tiling actually uses needs a different argument.

**Theorem.** Let a fixed real signed block polynomial have exactly two unit-circle maxima ±θ, with an ordinary Gaussian maximum (positive real part of the negative log curvature D). Suppose θ/π is rational and the phase α/π of the block value at the positive peak is irrational. The optimally normalized shell rejection for repetition counts b=2^k has **infinitely many distinct subsequential limits**. This asserts neither that the limits fill an interval nor that the dyadic phase visits are equidistributed.

In particular this holds for the fair pair/triple mixed block with the [63:62 resonance](https://github.com/eliottcassidy2000/math/commit/949a773a429227601e513e83215ea065b8e82129) under dyadic repetition (not a single uniform Lucas band). For literal full pair tilings it holds at every interior rational peak angle other than π/4, π/2 and 3π/4. At the exceptions use the established commensurate constants; when θ/π is irrational the ordinary Gaussian rule already has a single limit along every subsequence.

## The profile has finite fibres

Let h be the denominator of θ/π and L=π/h. Put
`K(u)=(1/h) Σ_(j=0)^(h−1) |cos(u−jθ)|.`
Since the residues jθ are equally spaced modulo π, K has period L. The two-peak leading profile C(δ) is, up to a strictly positive constant,
`∫_R exp(−a x²) K(δ+φ+b₀ x²) dx,`
with a=Re(1/(2D))>0, b₀=−Im(1/(2D)), and φ=arg(D^(−1/2)). The cited Gaussian theorem gives optimized rejection divided by its maximum exponential as C(bα)+o(1), with the fixed normalization consistently understood. If one starts with its subsequence formulation, compactness of the phase circle gives this o(1) statement: a sequence violating it would have a convergent phase subsequence.

In the distributional sense, K''+K is a positive multiple of a periodic point mass at just one point per period: each |cos| cusp has positive derivative jump and the translates place the cusps a distance L apart. If b₀=0, C is a translate and rescaling of K, strictly positive and sinusoidal on the open interval between successive cusps. Every value then has finitely many preimages.

If b₀≠0, C is continuously differentiable, since K is Lipschitz and integration pushes x² onto an atomless law, with bounded derivatives away from the finitely many cusp phases. By pushing forward x² in the differential equation, C''+C becomes a constant times a shifted and possibly reflected wrapped gamma density. Away from its one seam per period, that density is
`g(s)= Σ_(j≥0) (s+jL)^(−1/2) exp(−a(s+jL)/|b₀|),      0<s<L`
up to a positive scalar. Each term is strictly decreasing, and on compact subintervals its derivatives can be summed termwise. Thus on the single open period I between seams, C is smooth and its derivative Y solves Y''+Y=f where f has one strict sign throughout I.

Choose w(u)=cos(u−mid(I))>0 on I (L≤π). Then
`(w² (Y/w)')' = w f`
has one strict sign. If Y had three distinct zeros, Rolle would force two distinct zeros of (Y/w)', contradicting strict monotonicity of w²(Y/w)'. Thus Y has at most two zeros in I. A second use of Rolle shows a level of C has at most three preimages in I, and at most one at the seam. In particular the continuous prefactor profile cannot collapse an infinite phase limit set to a finite set. This avoids assuming analyticity *at* the seam, where the wrapped density is singular.

## Irrational doubling cannot have a finite limit set

Write z_k=2^k α modulo L. Its limit set is nonempty compact, and doubling maps it *onto* itself: continuity gives one inclusion and compactness of predecessor subsequences gives the other. If it were a finite set F, doubling would permute it and all its points would be rational multiples of L. Eventually z_k would stay arbitrarily close to F, so choose a small uniform neighborhood in which each point of F has a unique nearest branch, and doubling carries the nearest label forward to the next nearest label. In detail use ε less than one fourth the minimum separation in F and less than L/8; when both consecutive distances are below ε the two possible labels after doubling are at most 3ε apart and hence identical. For a singleton use only ε<L/8. The distance to F would then double at each such step, forcing it to be zero already. This would make α/L rational. Thus the phase limit set is infinite, and by the finite-fibre lemma its continuous image under C is infinite. Compactness and the o(1) Gaussian formula identify that image exactly as the limit set of the normalized rejection.

This differs from the full-integer phase density argument. Irrationality by itself does not imply a dense doubling orbit: the irrational number with binary ones only at positions j! (j≥2) has a doubling limit set contained in {0} together with the numbers 2^(−r), r≥1, since later gaps between ones tend to infinity. That control also explains why an interval conclusion would need genuinely new arithmetic about the specific block phase. Everything here concerns offline fair rejection, not a Gilbreath prime-input proof.
