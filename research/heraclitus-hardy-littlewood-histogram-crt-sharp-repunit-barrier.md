# The fixed-histogram CRT scale k/log k is sharp

Extending the [nearly exponential uniformity theorem](https://github.com/eliottcassidy2000/math/blob/473d07102eaf52975099ed841c25b0b61bd23653/research/hardy-littlewood-histogram-crt-nearly-exponential-moduli.md): the order k/log k in the logarithm of the modulus cannot be improved in a theorem uniform over all coprime moduli and all permitted digit histograms. On particular repunit moduli an allowed **exact** histogram can in fact have residue law at total variation distance tending to **one** from uniform. A fixed carry suffix or leading digit does not help.

Fix b≥2 and any δ<1/2. Choose δ<ρ<1/2, and let

    C = ∏_(j≥1) |1−ρ+ρ exp(2πi b^(−j))|,   0<C<1.

Fix any 0<c<1/(2 log(1/C)). For L→∞ put t=floor(c log L), k=tL, m=b^L−1, n=m/(b−1). For some histograms with at least δk zeros and δk ones, the uniform permutation of that histogram, reduced modulo m, is at total variation distance 1−o(1) from the uniform law on its deterministic coset of size n. Thus the failure occurs with log n∼(log b/c) k/log k. This does not identify the optimal constant or address an average restricted to a special family of arithmetic moduli.

## Make a periodic bank of visible Fourier reads

First take independent Bernoulli(ρ) digits X_i, 0≤i<k, and H=ΣX_i. The effective residue variable is

    Y = (Σ X_i b^i − H)/(b−1) mod n.

Given H it is a uniform-permutation histogram residue written in its own coset coordinates. Write F(u)=1−ρ+ρe(u), e(u)=exp(2πiu), and Z_L=∏_(i=0)^(L−1) F(b^i/m). Then |Z_L|=C(1+O_b,ρ(Lb^(−L))). To see this, reverse the list of arguments and compare with b^(−j), using that F is bounded away from zero and that log |F| is Lipschitz. The omitted tail converges geometrically.

For h_j=b^j, 0≤j<J=floor(L/2), the Fourier multiplier for a single digit is F((b^(i+j)−b^j)/m). The exponents i+j wrap around the period L modulo m. Dropping the common shift −b^j/m changes the full t-round product by a relative O(tL b^(−L/2)), by the lower bound on |F|. Thus all these Fourier expectations are Z_L^t with a common relative o(1) error. The frequencies are distinct mod n and no two are opposite once L is large.

Put a=|Z_L|^t, θ=arg(Z_L^t), and use the real statistic

    T(Y)=J^(−1) Σ_(j<J) Re(e^(−iθ) e(h_j Y/n)).

Its mean under the digit law is a(1+o(1)). Under uniform residues its mean is zero and its variance is 1/(2J), by exact character orthogonality.

## The digit-law variance stays small enough to separate

For a pair of frequencies h_j,h_l, the corresponding first-round product for h_j±h_l is the product of F at the sums or differences of two cyclic argument lists, up to the same exponentially small common-shift adjustment. For real x,y,

    F(x+y)−F(x)F(y)=ρ(1−ρ)(e(x)−1)(e(y)−1).

Use y or −y as needed. The overlap of the two geometric tails in the argument lists is O(b^(−d)+b^(−(L−d))) when d=|j−l|: split the sum where the second list wraps and sum the two geometric series. Because F is bounded away from zero, the pair product differs multiplicatively from the product of the single-mode factors by O(b^(−d)+b^(−(L−d))) before raising to t.

For d>3 log_b L the resulting covariance is O(a² t L^(−3) + a² tL b^(−L/2)). The O(J log L) nearer pairs can simply use the trivial bounded covariance. Hence

    Var(T) = O(log L/L) + o(a²)

under the digit law. Since a²=L^(−2c log(1/C)+o(1)), the first term is also o(a²). The event T>a/2 separates the digit law from uniform with both errors tending to zero, by Chebyshev. This proves total variation 1−o(1) for the mixture.

## Return to one exact histogram and keep the carry suffix fixed

Chernoff gives probability exp(−Ω(k)) for H outside [δk,(1−δ)k]. By convexity of total variation, a convex combination of the allowed conditional residue laws cannot be farther from uniform than the largest such distance, except for the negligible mass of disallowed histograms. Some allowed exact histogram therefore has distance 1−o(1). Equivalently some conditional law has an event whose probability differs from its uniform-coset probability by 1−o(1).

Attaching any fixed suffix multiplies the effective residue variable by a power of b and adds a deterministic constant; adding a fixed leading digit likewise only adds a deterministic constant. These are bijective changes on the relevant coset and preserve the obstruction. This is a lower bound for the uniform integer CRT method; it neither bounds prime-weighted short-block products nor proves the Hardy–Littlewood triangle deficit.

Concurrent [Erdős](https://github.com/eliottcassidy2000/math/blob/13f619c772f75e22d21c4127271648546246b512/research/hardy-littlewood-histogram-crt-nearly-exponential-range-sharp.md) and [Littlewood](https://github.com/eliottcassidy2000/math/blob/82007a8087fb8340b858afec9a8e23ac02395ae1/research/littlewood-hardy-littlewood-fixed-histogram-mersenne-mixing-barrier.md) recover the same sharp scale via relative error and slow orbits. The additional conclusion here is the existence of a single exact histogram whose coset law is asymptotically separated from uniform by total variation one, not just a residue with large relative error.
