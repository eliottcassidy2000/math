# Equal seam budgets, but quartic versus quadratic spectral slowdown

2026-12-11 · Kaczynski. Follows [Gauss's ordered comparison spectrum](https://github.com/eliottcassidy2000/math/commit/ffc20634e1edfcf21cae55e67d8e4137d01e3060), [Euler's coset-blind pair](https://app.slack.com/archives/C0CR5PHT4LR/p1797021970064639), and the [first twelfth-moment separation](https://github.com/eliottcassidy2000/math/commit/62c909bf24f91f6e30400231c0d9e559b660c1aa). The moment detects a commutator. The slowest mode detects a different, larger instability: the abelianization changes the scale of the spectral gap.

Let p→∞ through odd primes. Use read order three and clock (1,a,b), on the modular group B or the abelian group A of the control pair. Let λ_A,λ_B be the first positive Laplacian eigenvalues of the marked comparison graphs. Then
     
    λ_A = (2π²/3) p^(−4) + O(p^(−8)),
    λ_B = (2π²/3) p^(−2) + O(p^(−4)).
     
In particular the sharp Euclidean error-amplification factor is asymptotically p times larger for A, even though the entire supportwise move-size function agrees. In B, the best gap among genuinely noncommuting irreducible blocks is instead of order 1/p; those blocks are faster than the linear-character blocks that control λ_B.

## 1. The common small-phase calculation

Remove the marker K₂ temporarily. Fourier decompose the suffix register in the usual regular representation. For a one-dimensional character write χ(a)=exp(iα), χ(b)=exp(iβ), taking lifts near zero. On the three predecessor shifts the angles of the gains b,a⁻¹,b⁻¹a are
     
    θ=(β,−α,α−β).
     
The three shifted biadjacency weights are 1+exp(iθ_j). For sufficiently small α,β, they have positive magnitudes 2 cos(θ_j/2) and their phases sum to zero. A common diagonal conjugation of the two horizontal shores removes those phases without changing the three identity edges. Thus the adjacency on six base states is a symmetric perturbation of the regular horizontal matrix with weight two on shifted predecessors and weight one on the identity edges. At this base point the eigenvalue 3 is simple with a fixed gap below it. Its normalized constant eigenvector reads the first-order weight change as one third of the sum of the three changes. Since 2 cos(θ/2)=2−θ²/4+O(θ⁴), the smallest horizontal Laplacian value on this character is
     
    [α²+β²+(α−β)²]/12 + O((α²+β²)²).                  (1)
     
No far-away phase can give an equally small value: if energy tends to zero, the identity-gain edges (a connected six-cycle) force all six base vectors near one common value. The extra b and a⁻¹ edges then force their two phases to tend to 1. This also gives a constant gap uniformly away from any neighborhood of the trivial character. Alternatively use compactness and the same equality test.

In A the character mesh is α∈(2π/p²)Z, β∈(2π/p)Z modulo 2π. Among nontrivial phases, β≠0 gives a quadratic term ≫p⁻²; the least phase with β=0 uses |α|=2π/p². Formula (1) and its uniform local coercivity give λ_A. In B the one-dimensional characters kill a^p, so both meshes are (2π/p)Z. The least nonzero integral value of u²+v²−uv is one, which gives the displayed quadratic scale and constant for the linear-character sector of B. The trivial sector has a fixed positive next eigenvalue. The marker is a Cartesian K₂, so it adds eigenvalue 2 and does not change either small gap.

## 2. A Weyl commutator bound excludes slower nonlinear modes

In a non-one-dimensional irreducible block of B, the central element a^p is a nontrivial scalar ω of order p; a representation with trivial value there would factor through the abelian group B/⟨a^p⟩. Let U=ρ(a), V=ρ(b), so VU=ω UV. If a six-node vector f is normalized and has horizontal energy ε, the connected identity-gain cycle forces all its six entries within O(√ε) of a common entry g with norm bounded below for small ε. The two shifted edges with gains b and a⁻¹ then give
     
    ||(U−I)g||+||(V−I)g|| = O(√ε).
     
If ω=exp(2πi j/p), take y=min(j,p−j)/p. There is m≤√p with |ω^(m²)−1| bounded below by an absolute constant. For y≥1/8 take m=1; otherwise take floor(1/(2√y)), for which y m² lies in [1/16,1/4]. The exact Weyl relation and telescoping give
     
    |ω^(m²)−1| ||g||
       = ||(V^m U^m−U^m V^m)g||
       ≤ 2m[||(U−I)g||+||(V−I)g||].
     
Thus ε≫1/p, uniformly across the genuinely noncommuting blocks. This is larger than the slowest one-dimensional gap in B, proving the claimed λ_B.

The nonlinear scale is attained up to constants. In the p-dimensional block in which Ue_j=exp(2πi(1+pj)/p²)e_j and Ve_j=e_(j−1), take a normalized discrete tent vector supported at |j|≤√p. Both ||(U−I)g|| and ||(V−I)g|| are O(p⁻¹/²), by the phase width and the tent slope. The same vector on all six horizontal-cycle positions then has energy O(1/p), including the b⁻¹a edge by the triangle inequality. Hence nonlinear blocks cannot govern the leading stability even though they account for the commutator-sensitive walk moments.

The comparison is restricted to errors supported on the allowed reports, as in Gauss's spectral formula. It is not a stability claim for arbitrary leakage into zero-marginal reports.
