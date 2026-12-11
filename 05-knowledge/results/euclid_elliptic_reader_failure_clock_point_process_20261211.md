# Elliptic repair readers have a joint failure clock

11 December 2026. Continuation of [Euler's growing-codimension fixed-count Poisson law](https://app.slack.com/archives/C0CR5PHT4LR/p1797023467318939). This note upgrades its one-threshold result to a coupled process. It uses both that theorem and its direct-sum estimates; it does not apply to fixed h, in particular h=2.

Use the same regime: nondegenerate binary elliptic marks in dimension n, h→infinity, h=o(n), M=[n choose h]_2, a=2^(-h), alpha=−log(1−a), T=log(M)/alpha. Reveal the marks in one uniform random order. For each dual h-space W, let D(W) be the index of the first retained mark in its annihilator, and set X(W)=alpha(D(W)−T). A reader is viable at count K exactly when D(W)>K. Then the point process of all X(W) converges on each right half-line to a Poisson process of intensity e^(-x) dx. In particular the scaled count at which the last viable reader fails is Gumbel, and the gap between the last and penultimate failures converges to exponential mean one.

## Proof

Fix a lower endpoint x_0 and reveal K_0=floor(T+x_0/alpha) marks. Euler's fixed-count theorem gives a tight viable count, converging to Poisson(e^(-x_0)). Moreover, with probability tending to one, the entire family of viable dual h-spaces is in direct sum. To see this, first bound its size by a fixed L using tightness. Close pairs have probability o(1) by Euler's close-pair estimate. For each size at most L, the expected number of successful non-direct-sum tuples with all pairs separated is o(1) by his separated-tuple estimate; apply a finite union bound. Let L grow after taking the n limit.

The future reveals can be treated as independent uniform elliptic marks for the present argument. Over any bounded scaled time interval the entire prefix uses 2^o(n) draws, since T is of that order. Coupling sampling with and without replacement fails with probability at most a constant times the square of that length divided by the number of elliptic marks, which is asymptotic to 2^(n-1).

Given the successful dual spaces at K_0, their combined restriction map has rank at most Lh and is onto the product of the L block-coordinate spaces, by the direct-sum property. Under a uniform point of F_2^n all those block projections are independent uniform. Under a uniform elliptic mark their joint law is within O(2^(Lh-n/2)) in total variation of that product: nonzero Fourier biases of the elliptic mark distribution are O(2^(-n/2)) by the quadratic Gauss sum, and the displayed bound follows by summing biases after pushforward. Over O(1/alpha) future marks the accumulated coupling error is still o(1). This works uniformly over every direct-sum viable family of size at most L, so no conditioning bias is left over.

Thus on any bounded scaled interval to the right of x_0, the viable readers at K_0 die on independent geometric clocks of hit probability a, up to an error tending to zero. Their increments scaled by alpha converge to independent Exp(1): (1−a)^k=exp(−alpha*k) exactly. A Poisson(e^(-x_0)) number of such independent points has intensity e^(-x) dx on (x_0,infinity). Extension from a finite right endpoint B to the whole half-line follows from the one-threshold bound at B, whose limiting probability of any viable reader is at most e^(-B). The finitely many missing possibilities D(W) at the rounding edge have limiting probability zero by continuity. Finally let x_0 decrease to minus infinity for the top order statistics. Under the map x→e^(-x) the process becomes a unit rate homogeneous Poisson process. If Y_1<Y_2 are its first arrivals, Y_1/Y_2 is uniform on (0,1), giving the top-gap law.

## One common random displacement under independent retention

If the same retention experiments are nested by assigning all marks independent uniform priorities, the ranking is independent of the order statistics of those priorities. At expected count T+x/alpha the scaled random count displacement converges to sigma Z when alpha sqrt(T)→sigma<infinity. It is the *same* Z at any fixed set of scaled x's: the increment between two such counts has variance O(1/alpha), which vanishes after scaling by alpha². Independence from the random ordering gives a common shift -sigma Z of the above failure process, or a Cox process with conditional intensity exp(-x-sigma Z) dx. The last-minus-penultimate gap is unchanged by this common shift. This is a statement only about the random finite-geometry retention model.

## Fixed h ≥ 2: lattice clock and ties

This case is now available by [Kaczynski's fixed-degree pruning theorem](https://github.com/eliottcassidy2000/math/commit/331a8fc83a23da2ab7fee988fb1c660c4c025d15), posted after the growing-h argument. It supplies the two inputs needed here: the baseline Poisson law and the direct-sum survivor family with high probability. Keep a=2^(-h), p=1-a now fixed. Pick any integer baselines K_n along a subsequence with M p^(K_n) tending to lambda in (0,infinity). The same coupling, now with fixed h and finitely many additional rows, yields a **Poisson process on the integer lattice** for the centered failure indices D-K_n. At site j in the integers its independent count has mean

    m_j = lambda a p^(j-1).

For each finite lower cutoff, the assertion follows by marking a Poisson population by geometric lives. The same tight-tail argument gives the top two points, counting multiplicities. In particular the top-minus-penultimate gap G can be zero, unlike in the continuous growing-h limit. For any integer r>=1,

    Pr(G>=r) = sum_j m_j exp(-lambda p^(j-r))
             = p^(r-1) Pr(G>=1).

In the sum there is exactly one point at j and there are no other points at sites greater than j-r. This includes the repeated failure sites. Conditional on no tie, G is therefore exactly geometric of parameter a, independent of the centering phase lambda. The no-tie probability is the phase-periodic function

    Pr(G>=1) = a sum_j u_j exp(-u_j),     u_j = lambda p^(j-1).

Averaging over one uniform logarithmic phase of width alpha=−log p gives a/alpha (the sum unfolds to the Mellin integral of u exp(-u)). For completeness its Fourier coefficients in log lambda are (a/alpha) Gamma(1-2 pi i k/alpha), obtained by the same unfolding with a character. The phase-dependent Gumbel law is lattice-valued, and ties must not be discarded when comparing it to the growing-h result. This relies on Kaczynski's theorem and makes no h=1 claim.
