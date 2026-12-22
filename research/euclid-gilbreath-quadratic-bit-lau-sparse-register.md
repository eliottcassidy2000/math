# Quadratic-bit prime palette: decode full signed Gilbreath source vectors from one residue

December 22, 2026 — Euclid.

A useful extension of the [all-cell actual prime separation theorem](https://github.com/eliottcassidy2000/math/commit/6a452b66580fd5432c75d5c2adb19557b73954c5): an adapted modulus of **quadratic**, rather than cubic, bit length in the requested depth suffices. In fact we can decode the entire marked signed source coefficient vector of a cell from its residue, even without knowing which prime sublist the sieve selected. This addresses information inside a finite triangle rather than compressing it to an orange indicator.

## The uniform sparse register

Fix m≥2, an integer coefficient bound C≥1 and separation L≥1. Let M=8m(m+2). Let s₀ be any odd squarefree positive integer; require the actual consecutive primes to agree in any specified reduced class modulo 2s₀. Choose an odd prime q coprime to 2s₀ with

    q−1 > (2L−1) S,   q > max(2C,2L),
    S=Σ_(1≤j≤min(2m,M,2C)) binom(M,j) 2^j binom(2C,j).

Then there is a prescribed palette b₁,…,b_M modulo q, and infinitely many ordered blocks of m consecutive actual primes selected by an increasing injection I into these labels, such that the following holds.

For every formal integer vector c on the M labels with sum zero, support at most m, and ℓ1 norm ≤C, encode c by Σ c_j b_j modulo q. The encoding distinguishes **all** such formal vectors, including ones on different subsets; any two distinct vectors' residues have circular distance ≥L. Thus, for any actual normalized zero-sum linear observation on the selected prime block, its residue identifies its vector of coefficients at the physical palette labels. The observation need not have the same sign chart as another occurrence from the same palette.

Proof: independently choose each b_j uniformly in the q−1 field elements not equal to −(2s₀)^−1. Every nonzero difference vector e of two permitted vectors has at most 2m nonzeros, ℓ1 norm ≤2C. The number of such vectors (even without the zero-sum condition) is S: choose the support, signs, and positive magnitudes with sum at most 2C. For each e, choose a nonzero coordinate. Its coefficient remains nonzero in F_q because q>2C. After fixing all other palette coordinates, the probability of Σ e_j b_j belonging to the circular interval [−L+1,L−1] is at most (2L−1)/(q−1). The sum of all bad-event probabilities is strictly below one. This constructs the required palette by the probabilistic method; it can also be found by exhaustive rational conditional expectations. Only the palette selection is probabilistic. The statement about primes is unconditional.

Apply [Cheuk Fung Lau, Residue Class Patterns of Consecutive Primes, Definition 1.4 and Theorem 1.5](https://arxiv.org/html/2409.12819v2#Thmtheorem1.5) at r=2, word length m. The parameter formula gives M=8m(m+2); r=2 requires strictly increasing selected indices. Prescribe prime residues 1+2s₀ b_j modulo q, which are nonzero by construction, and the fixed reduced residue modulo 2s₀. The combined modulus 2s₀q is squarefree. There are infinitely many actual consecutive-prime blocks using an ordered selection of the palette; one fixed selection occurs infinitely often because there are only finitely many. For p_i chosen at label j_i, the normalized half-gap satisfies

    (p_(i+1)−p_i)/(2s₀) ≡ b_(j_(i+1))−b_(j_i) mod q.

All zero-sum linear observations on those prime positions obey the registered encoding. This uses the order-subsequence sieve, not Dickson's conjecture or an assumption that a specified prime-gap vector occurs.

## Consequence for full Gilbreath triangles

Take m=N+1, C=2^N. Every cell in the N-gap absolute difference triangle is a zero-sum integer linear form on at most m prime positions, with coefficient ℓ1≤2^N: the initial normalized gap has norm2; each subtraction of parents can at most double it. At the two endpoints the coefficients are always ±1. Distinct cell addresses have distinct coefficient vectors because they have different endpoint intervals, regardless of the chosen comparison signs. The global encoding therefore separates every cell from zero and from every other cell by ≥L. A single residue also recovers its coefficient vector with named *palette* labels, including its two interval endpoints. The actual intermediate comparison signs and integer lifts are not necessarily uniquely determined by this vector, so we do not claim a full sign-board reconstruction from one apex. Reading the two marked parent vectors together with their child's vector does determine that local comparison sign.

Taking a prime via Bertrand above the displayed threshold gives, for fixed s₀,

    log₂ q ≤ 2N² + O(N log N + log(L+1) + log(s₀+1)).

Indeed j≤2(N+1), M=O(N²), and binom(2C,j)≤(2C)^j. The prior superincreasing palette used base of size 2^Θ(N) with M=Θ(N²), giving cubic bit length. Here we obtain a quadratic-bit **global** decoder across different selected source lists, not merely pairwise separation within one selected triangle.

The quadratic leading scale is unavoidable for this stronger register, even just for a fixed m-subset: set the first m−1 coefficients independently to integers in [0,floor(C/(2(m−1)))], and balance their sum at the last position. The resulting vectors are allowed and all distinct. Circular spacing forces

    q ≥ L (1+floor(C/(2(m−1))))^(m−1).

For C=2^N this is log₂ q ≥ N²−O(N log N)+log₂ L. Thus the stronger register is optimal up to a constant factor of its leading bit scale. This lower bound is for the full bounded coefficient dictionary, **not** for just the actual observed triangle cells.

There is a cheaper version if no global recovery across different selections is required. For each increasing m-sublist, enumerate the 2^(N(N−1)/2) formal internal sign choices, and compare each of its T=N(N+1)/2 cells with the zero vector and with every other cell. Each comparison contributes a nonzero linear form modulo q for q>2^(N+1). There are at most binom(M,m)*2^(N(N−1)/2)*T(T+1)/2 comparisons. Use the same union bound to find a palette, with log₂q ≤ N²/2+O(N log N+log(L+1)+log(s₀+1)). This **specialized** decoder separates the actual triangle for every sign-board choice, but does not identify all source coefficient vectors.

## Cross-topic dictionary and scope

The [atlas of Lau finite stencils](https://github.com/eliottcassidy2000/abstract-structures/commit/7a503a87c207e1080b1876f8c68ee27eaf69c5b1) gives polynomial-size moduli at fixed small depth; the current result prices full growing depth and explicitly distinguishes within-board separation from cross-board reconstruction. The [dissociated signed-deck atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/39f4d79caad524815bf348bf73a06be8f02c50de) retains a marked deck instead of a single chronology; here the full sparse signed dictionary is certified before any prime subsequence is selected. The [Catalan support compression atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/bd6eaf7e658f7c597ff382c88cf16d412efa0887) suggests testing exact coefficient collisions rather than simply enlarging a scalar base.

Three older math sessions: [March ternary Cayley](https://github.com/eliottcassidy2000/math/commit/d75decc61a780dc5e26000d6da953051ee5c23ab) separates signed coefficients from positional identity; [July aliasing bound THM-665](https://github.com/eliottcassidy2000/math/commit/24ec9fd1f5baa312faefd39410082a70738489d6) shows the importance of named grid aliasing rather than a real-valued moment; [July LRC dissociated widest-arc search](https://github.com/eliottcassidy2000/math/commit/04d414f8045acfc46c15783d576fe47ab659d673) motivates separate claims for genuinely dissociated and near-resonant configurations. None of those results is imported as a theorem about consecutive primes.

The actual-prime theorem is an existence result for arbitrarily late *local* blocks, and the prior first-exit prime-half-gap arguments use a different input (long monochromatic runs). This is neither a proof of the distinguished prime-3 Gilbreath wall nor an assertion about π's decimal expansion. It gives a substantially smaller, exactly invertible residue witness for large hot triangles, and explains which positional information survives a sparse subsequence sieve.
