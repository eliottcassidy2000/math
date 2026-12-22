# One phase bit on the rook metagraph attains the optimal fast-excursion gap

2026-12-22. Extends [Neményi's arithmetic-star rook metagraph](https://github.com/eliottcassidy2000/math/blob/0c0f4d3237e7aecca6644617b8c31a395a3d8db0/research/nemenyi-star-arithmetic-twelve-lagrangian-rook-metagraph-mixing.md) and [Parmenides's optimal reversible local gap](https://app.slack.com/archives/C0CR5PHT4LR/p1797927764709939). No new geometric moves are added. We refine the zero-column state by an arrival/departure phase bit.

Generalize to the rook graph K_n Cartesian K_(n+1), n>=2. Rich states R_i=(i,i) have stationary weight W. Offdiagonal O_ij=(i,j), i!=j, j!=0, and zero-column C_i=(i,0) have weight one. Allow finite Markov lifts of the low vertices preserving these aggregated weights, retaining each rich vertex as a singleton; every projected transition is a rook edge or a hold. Consider fixed fast-excursion families: the low-to-low transition matrix is fixed and transient, and rich departures scale as fixed flow/W.

**Theorem.** The optimal leading absolute spectral gap in this class is
    (n+n/[2(n-1)])/W + O(W^-2).
An explicit lift needs only n extra states, splitting each C_i into two states A_i,B_i of weight 1/2. No splitting of rich or offdiagonal states is necessary.

## Sharp flow budget

Use unnormalized stationary flows. A successful excursion from a rich vertex to a DIFFERENT rich vertex must either visit at least one offdiagonal site or visit at least two zero-column sites. The latter assertion follows because each zero-column site touches just its own rich vertex. Charge one unit for each offdiagonal visit and half for each zero-column visit (including repeats). Each successful excursion costs at least one. During a unit of stationary time the total available low visit charge is exactly n(n-1)+n/2, since the aggregated stationary masses are the specified ones. The claim also follows by summing expected excursion occupancies via the fundamental matrix of the transient low kernel.

Eliminating the low block near eigenvalue 1 produces the n-state effective generator Q/W on rich vertices. Q's offdiagonal entry Q_ij is the rich departure flow times the probability that the low excursion first returns at j; its rows sum to zero. Its negative trace is precisely total successful-excursion flow, so
    -tr Q <= n(n-1)+n/2.
At least one nonconstant eigenvalue has minus real part at most this divided by n-1; if Q is reducible the gap coefficient is zero. As W grows, eigenvalues near one are 1+lambda(Q)/W+o(1/W), by Schur complement. Hence limsup W times absolute spectral gap <= n+n/[2(n-1)]. This reasoning covers fixed transient low kernels as stated; it does not claim an exact finite-W optimum for arbitrary W-dependent lifts, or a bound on a nonnormal chain's total variation mixing solely from eigenvalues.

## Attaining transition, stationary weights and exact characteristic polynomial

From R_i:
- hold with probability 1-(n-1/2)/W;
- move to each O_ij with probability 1/W;
- move to A_i with probability 1/(2W).

From O_ij go deterministically to R_j. From A_i go uniformly to B_j for j!=i. From B_i go deterministically to R_i. Thus A_i and B_i project to the SAME zero site, and their external moves are rook edges. All incoming weights check exactly: O_ij receives weight 1; A_i receives 1/2; B_i receives (n-1)*(1/2)/(n-1)=1/2; R_i receives n-1+1/2 beyond its hold. The support is irreducible with rich holds for W>n-1/2.

Every excursion succeeds and every visit pays exactly the required charge. Its effective rich jump rate to each different site is 1+1/[2(n-1)], giving -Q=n(1+1/[2(n-1)]) on the zero-sum subspace. This attains the sharp leading budget.

For the exact finite eigenvalues, if f is a right eigenfunction with eigenvalue lambda!=0, eliminate low values:
    f(O_ij)=f(R_j)/lambda,
    f(B_i)=f(R_i)/lambda,
    f(A_i)=sum_(j!=i) f(R_j)/[(n-1)lambda²].
The resulting rich matrix is a linear combination of I and J-I. Writing h=1-(n-1/2)/W, set
    f0(lambda)=lambda³-h lambda²-(n-1)lambda/W-1/(2W),
    f1(lambda)=lambda³-h lambda²+lambda/W+1/[2(n-1)W].
Full characteristic polynomial is lambda^(n(n-1)) f0(lambda) f1(lambda)^(n-1), by the low-block elimination (the low kernel is nilpotent). As W→∞, f0 has the constant root one; f1 has a simple near-one root with expansion 1-(n+n/[2(n-1)])/W+O(W^-2). All other roots tend to zero.

For the actual n=3,W=16385, there are 15 states. The nontrivial near-one root lies between 0.99977111117 and 0.99977111118 by exact integer signs at these decimal rationals. Factoring f0 by lambda-1 and f1 by the near-one root gives two quadratics whose other roots have modulus <0.01 (direct Vieta bounds). Thus the actual gap is **0.0002288888267**, coefficient 3.7503434, versus reversible optimum 0.00011003871 and uniform-edge Metropolis 0.00005396425. The one phase bit gives a factor >2 over optimal reversible and >4 over original Metropolis, while retaining the same projected graph and marginal continuation weights.

## Three archive connections

- [Snaky nonbacktracking Collatz placement lift](https://github.com/eliottcassidy2000/math/blob/f90543ecc476fcd6fd6ae0d79ed7668e6c9834bb/05-knowledge/results/snaky_nonbacktracking_collatz_lift_20261208/README.md): keeping a last-edge mark distinguishes real exits from rebounds that an unmarked geometric type allows. Our single arrival/departure bit forbids a wasted return without adding projected edges.
- [Moore six-cycle to paired odd triangles](https://github.com/eliottcassidy2000/math/blob/f90543ecc476fcd6fd6ae0d79ed7668e6c9834bb/05-knowledge/results/moore_square_trades_20261129/HEXAGON-LIFT.md): a period-three quotient remembers its six-step lift through midpoint partners. Here each zero site has two phase-specific ports; conflating them loses throughput.
- [October paid first-return Collatz kernels](https://github.com/eliottcassidy2000/math/blob/f90543ecc476fcd6fd6ae0d79ed7668e6c9834bb/05-knowledge/results/return_kernel_core_transplants_20261030/COLLATZ.md): charge actual excursions with a preserved source. Our first-return flow bound also uses actual excursion occupancy, not instantaneous marginals; its cost is exactly sharp in the lifted system.

This is a local sampling theorem on the marked arithmetic continuation graph. It neither gives a new arithmetic isogeny nor an algorithm for universal Collatz or Chan–Pak; the transferable principle is that an optimal flow decomposition can identify exactly which information a small local state must remember.
