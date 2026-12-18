# Two Mersenne blocks mix exactly inside the L^(3/4) histogram window

Let q=2^L−1. Choose a binary word uniformly among the words of length 2L and weight w, and reduce its value modulo q. Denote the residue law by P and uniform by U. Put Δ=w−L. Then:

* If Δ=o(L^(3/4)), TV(P,U)→0.
* If Δ/L^(3/4)→c for finite c, χ²(P,U)→exp(c⁴/3)−1. If c≠0, TV stays bounded away from zero.
* If |Δ|/L^(3/4)→∞, TV(P,U)→1.

In particular TV→0 **if and only if** Δ=o(L^(3/4)), by subsequences. A fixed binary suffix preserves TV and χ² by invertible affine transport. No prime indicators are used. This sharpens the [exact central result](https://github.com/eliottcassidy2000/math/blob/d3db70c60904a2ccc24fb3f164358ad67b34bd77/research/hardy-mersenne-two-balanced-blocks-total-variation.md); it addresses a whole residue law, unlike the [three-block one-residue quartic law](https://github.com/eliottcassidy2000/math/blob/fdcd18ba523eaf96c59b147b6d93878e8e44812d/research/hardy-littlewood-mersenne-three-blocks-central-mixing-quartic-bias.md).

## Collision saddle

Set p=w/(2L), δ=p−1/2. Draw two independent Bernoulli(p) two-block words of length 2L, and name their weights W₁,W₂. The tilted collision transfer weights a column (a,b) by its Bernoulli probability times z^a y^b, where a,b are the numbers of ones in the two words' respective columns. Retain the entry s→t when a−b=2t−s, with s,t in {−1,0,1}. As in the central proof, the cyclic carry is unique and the extreme states ±2 can occur only for an extreme complementary word pair, which cannot have equal weights. Thus the (w,w) coefficient of the trace is exactly Pr(collision,W₁=W₂=w).

Write h=p(1−p), d₀=1−4h+6h², d₁=2h−4h², d₂=h². These are the probabilities of the column difference 0,1,2. At z=y=1 the matrix is

    [d₁ d₁  0]
    [d₂ d₀ d₂]
    [0  d₁ d₁].

Its Perron value λ solves (λ−d₀)(λ−d₁)−2d₁d₂=0. The polynomial at λ=1/2 is −δ⁴(1+4δ²)² and its derivative there tends to 3/8. Consequently log(2λ)=(16/3)δ⁴+O(δ⁶).

For |Δ|=O(L^(3/4)), the bivariate coefficient is (1+o(1))λ^L/(πL), uniformly for bounded Δ/L^(3/4). Here are the saddle details. The centered central Hessian is diag(1/2,1/2) by the linked central proof and is continuous in p. The log derivatives at z=y=1 each differ from 2p by O(δ³): by symmetry in the two words they are equal, and the sum of the excesses is p(1−p) times the derivative with respect to p of log λ, by simultaneous Bernoulli exponential tilting. Thus the normalized Gaussian displacement is O(√L δ³)=o(1). The self-loop phases (0,0),(1,1) at state 0 and (1,0) at state 1 force the sole maximal torus point to be (1,1); the rest of the torus off a fixed neighborhood has a uniform gap by continuity. On the L^(−2/5) neighborhood, rescale by √L and use the converging Gaussian with negligible displacement and cubic remainder. On the remaining small annulus the uniformly negative real quadratic term bounds the tails. The trace contributes Perron amplitude 1. Meanwhile Pr(W₁=w)²=(1+o(1))/(πL) by Stirling. The identity 1+χ²=q Pr(collision | W₁=W₂=w) yields the stated limit. In particular it gives the upper mixing bound below the window.

## A rotation statistic proves nonmixing, not just a large second moment

The same argument works for any fixed R≥2 blocks as a one-sided obstruction. Use A(x)=L^(−1)∑_{j=0}^{L−1} exp(2πi·2^j x/q) and choose the real projection along the direction of its Bernoulli mean. A single character has independent-digit mean

    μ₀ = [∏_{i=0}^{L−1} (1−p+p exp(2πi·2^i/q))]^R,

where now p=w/(RL). The magnitude of the largest-phase factor is at least 2|δ|. All remaining factors have product bounded below by an absolute positive constant, since each has magnitude at least |cos(π·2^i/q)| and the remaining arguments decrease geometrically from a value bounded strictly below 1/2 (L≥3). Therefore |μ₀| ≥ c_R |δ|^R.

To compare one character under the fixed histogram, expose bits in descending order of its phase. On draw i the conditional probability differs from p by at most (i−1)/(RL−i+1); couple each draw to an independent Bernoulli(p) with that mismatch bound capped at 1. The phase in rank i is O_R(2^(−i/R)), so the sum of phase times mismatch is O_R(1/L). This uses the Lipschitz bound for the exponential, not a comparison of the entire digit laws. Every character has the same mean by exchangeability. The projected A thus has mean at least c_R|δ|^R−O_R(1/L), whereas uniform has mean zero.

A swap of two input bits changes projected A by at most 4π/L: for each bit, the rotated positive phase fractions sum to 1. Revealing a uniform fixed-weight tape one bit at a time gives a Doob martingale whose conditional-mean ranges are at most 4π/L. To couple the two possible next bits, swap that bit with a uniformly chosen available opposite bit in a completion; each conditional completion has the correct uniform law. Hence the variance under P is O_R(1/L); under U it is at most 1/L by orthogonality. Comparing means via a maximal coupling and Cauchy–Schwarz gives

    TV(P,U) ≥ m²/[2 (m²+Var_P A_proj+Var_U A_proj)],

where m is the projected mean under P. This is bounded below by a positive constant at |δ|≈L^(−1/(2R)). If |δ|≫L^(−1/(2R)), threshold at m/2 and use the two variance bounds to get TV→1, with 1−TV=O_R(1/(L|δ|^(2R))). For R=2 this closes the other two claims. For R>2 this is an obstruction only, not a matching upper bound. The method uses the same rotation family as the [rare-digit obstruction](https://github.com/eliottcassidy2000/math/blob/9858e6191bded544e38b913e79aa54e5bb85d225/research/hardy-littlewood-rare-digit-repunit-total-variation.md), but the new feature is a vanishing top Fourier factor at the fair histogram and a variance without logarithmic loss.

## Exact small checks

Brute force on the integers 0≤x<2^(2L), grouped by their popcount w and residue x mod q, agrees with the three-state trace on all 77 pairs (L,w) with 2≤L≤8, 0≤w≤2L. At L=8 the collision counts for w=8,9,10,11 are 756806, 602784, 307256, 103104. To replay the transfer, start once at each carry −1,0,1 with zero cumulative weights, advance L steps, enumerate a,b=0,1,2 with multiplicity binom(2,a)binom(2,b), retain t=(s+a−b)/2 only if integral and in range, and sum endpoints of equal start/end carry and weights (w,w).

## Hardy–Littlewood scope

The digit-power tally fixes a histogram, not the order of its digits. Within this repunit model it is therefore meaningful to discard order for average congruence mixing only in the quantified window. In particular the central O(√L) histogram band lies well inside the window. The obstruction is already present in the full integer pool; the mixing inside the window does not show mixing after weighting by the two prime indicators, nor prove the triangle deficit.
