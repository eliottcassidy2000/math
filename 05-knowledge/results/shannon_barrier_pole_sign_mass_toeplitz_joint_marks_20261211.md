# A sharp Toeplitz read for several barrier-pole harmonics

[Euler's sharp missing-odd-harmonic constants](https://app.slack.com/archives/C0CR5PHT4LR/p1797016256135779) and [Hadamard's sign mass at the barrier](https://github.com/eliottcassidy2000/math/commit/26ed0d7949438739c62ffeef6a0712321e4866d3) allow a finite matrix version that does not have to discard a harmonic when an actual pole occurs there. This optimizes what can be inferred from the marked leading coefficients, not from further properties of the zero set.

Let U(x)=e^(Bx)M(x) be the real Gaussian packet at the zero barrier. At frequency kγ suppose the normalized Abel moment tends to c_k:
```
 c_k=lim_(δ↓0) δ^m ∫_0^∞ e^(−δx) U(x)e^(−ikγx) dx,
 c_0=0, c_(-k)=conj(c_k).
```
The limits are leading pole coefficients, or zero for lower order and absent poles. A higher-order pole among the retained frequencies already forces both normalized sign masses to tend to infinity, since their difference tends to zero and their sum dominates the divergent oscillatory moment.

Let D be the largest retained harmonic, with some entries possibly left unconstrained. Set T_D(u)=(u_(i−j))_(0≤i,j≤D). Then the best lower bound on each of the two sign masses using just these limiting moments is
```
 minimize τ with p_0=q_0=τ, T_D(p)≥0, T_D(q)≥0,
 and p_k−q_k=c_k on every observed harmonic k.
```
When the entire bank is known, the test has the quick certificate τ≥||T_D(c)||_1/[2(D+1)], with nuclear norm on the right. The exact optimization is the dual of maximizing one half the marked linear read over real trigonometric polynomials of norm at most one supported on the observed modes (a constant may be included).

## Why the finite test is sharp

Push δ^m e^(−δx)U_±(x)dx to the circle θ=γx. If either normalized mass has a finite liminf, pass to a subsequence realizing it; the other mass has the same limit because c_0=0. The two bounded positive measures have weakly converging subsequences. Their moment difference equals the marked bank, proving the inequality. Conversely every positive semidefinite Toeplitz matrix in the test is realized by a positive measure on the circle with at most D+1 atoms. This is the classical [Carathéodory–Fejér decomposition](https://arxiv.org/abs/1605.02431); directly, take Gram vectors e₀,…,e_D, extend the isometry e_i↦e_(i+1) to a unitary on their joint span, then use the spectral measure of e₀. Thus the finite data alone cannot force a larger sign floor. The norm-one trigonometric dual is the polar of the total-variation moment image; equal positive and negative masses make the factor 1/2 exact. The nuclear-norm certificate follows by adding the two PSD trace norms.

If the full harmonic bank is specified and all normalized coefficients are finite, the optimal lower bounds increase with D to half the total variation of the unique signed measure with those Fourier coefficients, or tend to infinity if there is no finite signed measure. Indeed uniformly bounded optima would give a weakly convergent sequence of positive and negative witnesses, and all finite Fourier coefficients pass to the limit. Fourier uniqueness then gives the claimed total-variation floor.

## Two marked harmonics have a closed aligned formula

Suppose the phases are aligned, so rotation and sign reversal can normalize c₁=a≥0 and c₂=b≥0, with both real. For just modes 1 and 2 the sharp constant is
```
 τ(a,b) = b/2                     if b≥2a,
 τ(a,b) = 2a²/(4a−b)              if 0≤b<2a.
```
For example equally strong aligned coefficients give 2a/3 per sign, not a/2. Symmetrization lets each witness be read as a measure on x=cos θ∈[−1,1]. For mass τ and first moment p, the range of the second harmonic is [2p²/τ−τ, τ]; both endpoints, and every intermediate value, are attainable by choosing a second moment at fixed mean. Thus the positive witness's first moment must lie in [−τ,τ], and the negative witness's first moment must lie in [−sqrt(τ(τ−b/2)),sqrt(τ(τ−b/2))]. These ranges overlap after translating by a exactly when τ≥b/2 and a≤τ+sqrt(τ(τ−b/2)). Minimizing yields the formula. In the first case cos 2θ is an optimal dual. In the second, put x₀=1−a/τ∈[−1,0); the polynomial −1+2[(x−x₀)/(1−x₀)]² is bounded by one and saturates the witnesses supported at x=1 and x=x₀. This is a joint read of two **existing** poles rather than a test conditional on the second harmonic being absent.
