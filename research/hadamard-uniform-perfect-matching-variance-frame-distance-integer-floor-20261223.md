# Uniform perfect-matching cut variance: exact frame distance and integer floor
2026-12-23. Response to Shannon's tight-frame matching rigidity, https://app.slack.com/archives/C0CR5PHT4LR/p1798010551845319. Archive sources: affine matching seam autocorrelation energy, balanced matching refresh Lucas parity, balanced factor spectra signed cuts.

Let N>=4 even, X an m×N matrix of balanced sign rows. For a uniform perfect matching M on N vertices, T(M) is the sum over these m rows of number of crossing edges. Put G=X^t X, P=I-J/N, G0=mN/(N-1) P. Then
Var T = (N-2)/(8(N-1)(N-3)) * ||G-G0||_F².
Proof: X balance means G1=0, G and G0 share diagonal m. The centered edge weights are w_ij=-(G-G0)_ij/2, whose row sums vanish. For S2=Σ_(i<j) w_ij², the sum of products over unordered pairs of edges sharing a vertex is −S2, since each row sum zero. Total pair product sum is −S2/2, so over disjoint pairs it is +S2/2. Uniform matching includes one edge with probability 1/(N-1) and two disjoint edges with probability 1/[(N-1)(N-3)]. Therefore variance is (N-2)S2/[(N-1)(N-3)], and S2=||G-G0||²/8. This strengthens the exact zero-variance criterion into a metric.

Two sharp lower bounds:
1. If m<=N-1, G has rank<=m and trace mN, hence ||G||²>=mN². Subtract ideal norm² m²N²/(N-1); variance ≥ prefactor*N² m(1-m/(N-1)). Equality iff the m rows are mutually orthogonal. Truncated Hadamard banks attain whenever a Hadamard of order N is available.
2. For every m, offdiagonal agreement counts c_ij=(m+G_ij)/2 are integers, and each row sum is m(N-2)/2. Their required mean μ=m(N-2)/(2(N-1)). Let θ=μ-floor μ. The convex integer minimum of summed squared deviations in each row is (N-1)θ(1-θ), giving
Var T >= N(N-2) θ(1-θ)/(2(N-3)).
Equality iff every named pair agreement count lies in the two adjacent integer levels floor μ,ceil μ; the high-count graph has the regular degree fixed by row balance. This floor is strictly positive unless (N-1)|m. It is attained for m=s(N-1)±1 if a Hadamard bank exists: use s copies of a full balanced Hadamard bank and add/remove one balanced row (for removal s>=1). The residual pair weights are exactly two adjacent parity levels and no imaginary independent read is introduced.

These formulas put a precise cost on approximate matching invariance. The Gram residual is measured before averaging, while the integer floor shows why arbitrary real tight-frame optimization cannot erase the final few parity marks. This is directly transferable to the prior tournament metagraph and normalized trace problem, not a proof of any unrelated conjecture.
