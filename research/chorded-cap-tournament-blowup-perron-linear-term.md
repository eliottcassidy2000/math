# From factorial separation to an exact Perron linear term

The [balanced cospectral cap](./chorded-cap-cospectral-hamilton-factorial-separation.md) gives a factorial difference by freeing one more fiber from a forced run. Here the mechanism extends to every fixed tournament base and sharpens the error from O(w) to an explicit linear term plus O(log w). It applies to the same geometric cap realization, without changing any prescribed coordinates.

Let Q have q vertices and adjacency matrix A. Replace each vertex by a transitive block of w labeled vertices, and use Q for the directions between blocks. First suppose Q is strong with q>1. Put g(z)=exp(z)−1 and let

    Γ(Q) = max { ∏_i z_i : z_i>0,  ρ(A diag(g(z_i)))≤1 }.

Then the number H_Q(w) of Hamilton paths satisfies

    log H_Q(w) = q log(w!) − w log Γ(Q) + O_Q(log w).

For a general tournament, apply this to each nonsingleton strong component and add the answers. A singleton component has one forced transitive run, contributing exactly 0 to the logarithm. Thus the coefficient of w log w is exactly the number of base vertices on a directed cycle. In particular this does not rely on guessing a Hamilton cycle inside each fiber.

## Run series and coefficient upper bound

A path projects to a word in fiber names. Its maximal constant runs carry lengths ℓ≥1. Adjacent different names must form an arc of Q. For prescribed runs and lengths, the number of label assignments in each fiber is w! divided by the product of the ℓ! in that fiber: assign the labels to runs, then their transitive order is forced. Thus H_Q(w)/(w!)^q is the coefficient of z₁^w···z_q^w in the series of valid run words, with weight g(z_i) per run of name i. This series is

    1 + g(z)^T (I−B)^(-1) 1,  B=A diag(g(z_i)),

where g(z) is the column of individual weights. Take maximizing z from the capacity definition. Such a positive finite point exists: each vertex lies on a directed cycle, whose product of run weights must be at most 1 at spectral radius ≤1. If z_max→∞, a cycle through it forces another coordinate exponentially small in z_max, so the whole product tends to zero (the other coordinates are at most z_max). Likewise z_min→0 with bounded z_max drives the product to zero. Thus a maximum is attained away from all these ends, and the spectral-radius constraint is tight by scaling upward.

Let h be the positive right Perron vector for B at the optimum, where ρ(B)=1. Replace z by (1−1/w) z: convexity gives g((1−1/w) z_i)≤(1−1/w)g(z_i), and comparison on h bounds the resulting geometric series by O_Q(w). Nonnegativity of the coefficient then gives the upper bound poly(w)·Γ(Q)^(-w).

## Matched lower bound from balanced run counts

Write P_ij=B_ij h_j/h_i. It is a transition matrix, with positive stationary probabilities π_i from the left and right Perron vectors. The mean run length of the tilted factorial distribution

    Pr_i(L=ℓ)=z_i^ℓ/[ℓ! g(z_i)],  ℓ=1,2,...

is μ_i=z_i exp(z_i)/g(z_i). Differentiating the Perron root gives ∂logρ/∂log z_i=π_i μ_i. The maximizing condition for Σ log z_i on ρ=1 consequently makes every π_i μ_i equal, say to η>0. In other words, each fiber's stationary run frequency times its mean run length is the same. Equal occupancies select this common frame.

Take N=w/η. Approximate the balanced transition flow Nπ_iP_ij by integer transition counts n_ij with exact flow balance and bounded entry error. To do this, decompose the fixed stationary flow into finitely many directed cycle flows and round their N-scaled coefficients. Every base arc still gets positive count for large w. Let N_i=Σ_j n_ij. Then N_i μ_i=w+O_Q(1).

There are at least exp(−Σ_ij n_ij log P_ij−O_Q(log w)) rooted direction words with these cyclic transition counts. An elementary construction chooses ordered lists of the outgoing destinations at each vertex. For every nonroot vertex, prescribe its last destination along one fixed directed in-tree toward the root. Consuming these lists in order gives a single Euler word: if the tour stopped at the root with unused edges, in the balanced unused graph a nonroot vertex with unused edges could follow its unused last exits all the way to an unused exit at the root. This contradicts stopping. Distinct lists give distinct direction words, and the product of their multinomial counts has the asserted logarithm by Stirling; requiring each last exit costs only a fixed positive factor because its destination count is a positive proportion. Read the cyclic word starting at the root and omit the repeated root at the end. This gives exactly N_i runs of name i.

For each such word, summing its run-length assignments at fiber i contributes

    z_i^(−w) g(z_i)^(N_i) · Pr_i(L₁+...+L_(N_i)=w).

The probability is Θ_Q(w^(−1/2)): the fixed distribution is span one, has positive variance and exponential moments, and w lies a bounded distance from its mean. Equivalently, the usual lattice local central limit estimate follows here by Fourier inversion: the characteristic function has modulus strictly below one away from multiples of 2π and has the nondegenerate Gaussian expansion at zero. Finally log P_ij=log g(z_j)+log h_j−log h_i on arcs. Exact flow balance cancels the log h terms, leaving −Σ n_ij log P_ij=−Σ_i N_i log g(z_i). This cancels all the run-weight terms, proving the lower bound Γ(Q)^(-w) times a polynomial inverse and hence the claimed O(log w) error.

## Regular cap and the switching split

For a strongly connected d-out-regular tournament, set every z_i=log(1+1/d). Then B=A/d, π is uniform, and π_i μ_i is constant. The upper and lower proof at this point shows directly that the formula holds with Γ=[log(1+1/d)]^q, even without a separate uniqueness argument. In the unswitched eight-direction cap the infinity direction is forced; the finite Paley(7) quotient is 3-regular. Consequently

    log H_− = 7 log(w!) − 7w log(log(4/3)) + O(log w).

The switched strong eight-vertex quotient has

    log H_+ = 8 log(w!) − w log Γ(Q_+) + O(log w),

with Γ(Q_+) given by one finite positive Perron optimization. This identifies the previously unknown linear correction to the factorial gap. Neither adjacency spectrum equality of the two boards nor the triangle census determines this capacity.

In the [signed Collatz cap matching](./gauss-collatz-marked-matching-hamilton-log-log-law.md) the number of blocks grows with radius and a different log–log law arises. The [read-prime even-forest expansion](./chord-prime-hamilton-fourier-even-forests.md) and [first-shell hook exchanges](./chord-arc-chan-pak-two-cell-exchange-consecutive-odd-pairs.md) price different aspects of physical path data. This note treats fixed-base blow-ups and does not assert Chan–Pak coverage.
