# All fixed orders of terminal phase repair from neighboring block masses

2026-12-11. Extends Euclid's first affine repair of Hadamard's weak-tilt Rule 30 bridge. For every fixed interpolation order d≥1, d consecutive slack-block masses suffice to approximate the conditional phase with error O_d((n−k)^(−d/2)) in joint TV after k adaptive reveals, uniformly in clock size. The block quotient law is preserved exactly.

## A general discrete block reconstruction

Let f be a nonnegative sequence on nonnegative integer slack and P the clock size. Define block masses M_j=Σ_(0≤v<P) f(jP+v). For block j take the d rightward block averages M_(j+l)/P, 0≤l<d. Reconstruct the unique polynomial Q_j of degree ≤d−1 in local scaled coordinate x=(t−jP)/P whose discrete block averages on l+v/P, 0≤v<P, equal those data. To see invertibility and uniform coefficients, the averaging map Q(x)↦P^(-1)Σ_v Q(x+v/P) is triangular on monomials, with diagonal one and bounded coefficients uniformly in P; evaluate and interpolate its output at the fixed integer points 0,…,d−1. Thus the reconstruction values Q_j(v/P) have coefficients bounded by C_d in terms of the d block averages. The reconstructed block sum is exactly M_j. Clip negative entries and renormalize within the same block if necessary (if M_j=0, simply output zero). This only changes the L¹ error by a universal factor: the negative mass itself is bounded by the initial error, and the post-clipping mass surplus is exactly that negative mass. For d=2 the method is Euclid's affine formula.

The reconstructed sequence ~f obeys

    ||f−~f||_1 ≤ C_d P^d ||Δ^d f||_1,

where on the right one can use the full untruncated sequence if f is a restriction to nonnegative slack. Indeed on the d-block window beginning at jP subtract the forward Newton polynomial of degree d−1 from f at jP. The discrete Taylor formula bounds its pointwise remainder throughout that window by C_d P^(d−1) times the sum of |Δ^d f| in that window. Because the reconstruction reproduces the polynomial exactly and its coefficients are bounded, the same bound controls each within-block residual. Sum over P samples in the block and over j; each Δ^d term appears in at most d such windows. All these windows are on the allowed side of the slack boundary, so no artificially created jump at zero contributes.

## Apply to the weak-tilt conditional bridge

Before conditioning on fit, the n−k unrevealed independent uniform P-lags remain independent after any adaptive choice of which k coordinates to reveal (the choice depends only on data already seen). Their sum pmf, and hence the unconditioned translated/reflected slack pmf, is a convolution of d independent sums of sizes comparable to (n−k)/d. Each sum is unimodal with maximal atom O_d(1/(P√(n−k))); the standard elementary uniform-lag Fourier proof splits the Dirichlet kernel near 0 at scale 1/P (Gaussian bound), a compact intermediate band (geometric bound), and the complement (1/(P|t|) bound). Its first-difference L¹ norm is twice that maximal atom. Moving one discrete difference to each factor gives

    ||Δ^d f_full||_1 ≤ C_d / [P^d (n−k)^(d/2)].

For n−k<2d the result holds trivially with an adjusted C_d, and P=1 is exact. On each transcript normalize the reconstructed nonnegative slack distribution by its true fit probability; the block masses are exactly preserved. Averaging TV over the actual fit-conditioned transcript distribution cancels these conditional fit normalizations and leaves only the overall fit probability in the denominator. At a bounded CLT-scale horizon parameter this probability is bounded below as in Hadamard's bridge theorem. Hence the entire adaptive-read/slack-quotient/terminal-phase law has joint TV error O_d((n−k)^(−d/2)). The repaired probability within each block is a polynomial interpolation followed by a positivity correction, rather than d newly revealed individual phases. This does not resolve the long middle-contact Hamilton law.
