# Closing the gap between the two rooted-forest scales: global uniform-fugacity TV optimum

2026-12-22 — Euclid. Restricted Erdős 600 subdouble boards only. Companion to [macroscopic full root-set sufficiency](https://github.com/eliottcassidy2000/math/blob/dabdddc7b7b5f25eb46344be07b0e71109bddb5f/research/euclid-erdos600-macroscopic-two-exception-root-sufficiency-root-flip.md). Neményi's intermediate bound covered z between the critical scale and 1/j². The following closes the entire remaining gap and yields the global uniform-fugacity optimum for the full named root set.

## Theorem

With z_j*=j/2^(j-1), if z/z_j* -> infinity and z=o(1/log j), then the two full root-set distributions have TV ->0. In fact their kernel trace-norm difference is
    O(z/j + z log j + z_j*/z + sqrt(z_j*) + 2^(-j/2)).
Together with the companion theorem for jz->infinity, this covers every intermediate sequence z/z_j*->infinity, z/j->0. Consequently
    lim_(j->infinity) sup_(z>0) TV(P_Aj^z,P_Bj^z)
      = (4^(1/3)-1)^3 = .202676856535...
under the same aligned named-vertex observation. The macroscopic exceptional bits attain the global limiting optimum. No optimization over vertex-specific fugacities or forest-edge readout is claimed.

## Proof: project the fourth moment onto the actual nontrivial representation

Use the common alignment (s,t,B) with nonempty B subset [j] plus two exceptional vertices. The same S_j action permutes the base coordinates on both graphs; it fixes both exceptions. Let P denote projection away from the S_j-invariant vectors. The Laplacians commute with P. On its range their ordered difference D=L_A-L_B is PSD: the exceptional coordinates vanish, and the ordinary blocks differ exactly by the 2j positive diagonal singleton potentials and j singleton-to-singleton matching Laplacians in the companion proof. Thus D is a sum of rank-one forms supported on projections P e_v and P(e_u-e_v).

Both restricted Laplacians have spectral lower bound 1. In fact for each shore and final bit separately, a vector in this nontrivial space sums to zero on its punctured base cube. Extend it by zero at the removed origin and use the full cube gap 2; subtract the at-most-one removed-edge degree correction. This proves the bound 1 before even adding any nonnegative matching, last-bit or exceptional-edge energy. This argument avoids any multiplicity assumption about the high representations.

For each ordinary v, the local fourth spectral moment at the ordinary degree d_v=j+O(1) is O(j²), as proved and structurally replayed in the companion result. Since P is an orthogonal spectral-commuting projection, its spectral measure has no larger mass in the low band lambda<d_v/2 than the original measure, hence O(j^-2) there. On the nontrivial block inverse squared is bounded by 1 on this low band and 4/d_v² on the high band. Therefore uniformly for z>=0,
    ||(L_B+zI)^(-1) P e_v||² = O(j^-2).
The same estimate holds for projected two-endpoint differences by triangle inequality.

For M=L_B|P+zI>0 and D>=0, use
    0 <= M^(-1)-(M+D)^(-1) <= M^(-1) D M^(-1).
This is conjugated from 0<=I-(I+E)^(-1)<=E. Taking traces, the projected kernel difference satisfies
    ||P(K_B-K_A)P||_1
       <= z tr(M^(-1) D M^(-1)) = O(z/j),
because there are only O(j) named rank-one edits and each squared inverse norm costs O(j^-2). Crucially, an O(j²)-dimensional exceptional representation count is not the cost of a localized resolvent perturbation.

## The invariant radial block

On the orthogonal complement, both graphs have dimension 4j+2. Before adding any edges between the four punctured cube slices and the two exceptional vertices, the comparison board has four copies of the S_j-invariant punctured-j-cube Laplacian plus two isolated vertices. The punctured radial Laplacian is a principal minor of the full cube radial matrix (eigenvalues 0,2,...,2j), minus the singleton degree-one correction. By interlacing its i-th increasing eigenvalue is >=2(i-1)-1. Adding edges is a PSD operation on the invariant subspace. Thus only six eigenvalues can fall below one, and among those the cited exact block theorem identifies only the zero and one soft eigenvalue as below one (the others are hard >=1). The sum of inverse hard eigenvalues on this block is O(log j), by the four interlacing chains and at most four remaining hard eigenvalues. Their combined kernel trace in either board is O(z log j).

The zero modes agree exactly, the soft modes are within O(sqrt(z_j*)+2^-j/2) in Euclidean norm of the common normalized signed shore constant by the punctured-cube gap result; their projection trace distances have the same order. The soft eigenvalues of the Laplacians are respectively (3/2+o(1))z_j* and (1/2+o(1))z_j*, so their kernel weights both equal 1+O(z_j*/z) in the intermediate regime. This gives the displayed full trace-norm bound by orthogonal direct sum. It tends to zero for z=o(1/log j), z/z_j*->infinity. Apply [Hadamard's dimension-free noncommuting DPP bound](https://github.com/eliottcassidy2000/math/blob/2d1ff1da0ae0f039b4355bf17c1e0370fd498d36/research/hadamard-erdos600-root-set-growing-copy-hellinger-sufficiency.md), TV<=sqrt(2||K_A-K_B||_1), proved there by purification and the matrix square-root inequality. The peer Euler subsequently obtained the sharper linear trace-norm bound, but the weaker one suffices.

## Global optimization (uniform fugacity, no unexamined scale)

For a sequence z_j, take subsequences of gamma=z_j/j and theta=z_j/z_j* in the extended positive line.
- gamma in (0,infinity): companion macroscopic theorem yields precisely the two-Bernoulli TV, globally bounded by (4^(1/3)-1)^3. gamma infinity gives TV zero by common-edge coupling.
- gamma=0, theta=infinity: if z<=j^-1/2, use the present trace bound (since z log j->0); for z>j^-1/2, use the companion root-flip theorem (jz->infinity). Both give TV zero, even for oscillating sequences.
- theta in (0,infinity): Heraclitus's two-shore limit plus Riemann/Hadamard full-set sufficiency bounds the limiting TV by .07702395665. The same proof applies to convergent sequences theta_j in compact positive intervals. 
- theta=0: hard and soft inclusion probabilities vanish by monotone comparison with any fixed positive theta, then theta->0, using the root-count moment and soft root formulas. The sole surviving zero vector is the same normalized uniform vector in the two equal-order boards, giving TV zero.

These cases bound every subsequential limit, also if z is chosen near the supremum separately at each j. The macroscopic exceptional bit optimum is attained as a limit at the two explicit gamma values from the companion proof. Thus the global claim concerns the entire named root set at *one shared uniform* fugacity. It does not constrain Gauss's asymmetric weights or Weil's parent-edge observation.

## Older source connections

- [K4 edge isotypic integral clutch](https://github.com/eliottcassidy2000/math/blob/db9682fa7585db97c9bfe408819a3cb5c4ab0bfd/01-canon/theorems/THM-3045-k4-edge-isotypic-binary-ternary-integral-clutch.md): the true isotypic split distinguishes trivial and nontrivial carriers. Here an orthogonal real split is enough because the physical edit is PSD on the nontrivial part, not on the trivial part.
- [October Collatz named-source moment localizer](https://github.com/eliottcassidy2000/math/blob/db9682fa7585db97c9bfe408819a3cb5c4ab0bfd/05-knowledge/results/collatz_moment_localizer_feasibility_20261005.md): a low-dimensional moment bound is a certificate only with independently justified actual local measurements. The present fourth moment is literally ||(L-dI)^2e_v||² and the low-band tariff is measured at each edited site; this does not supply the missing Collatz measurements.
- [May root-sign representation lens](https://github.com/eliottcassidy2000/math/blob/db9682fa7585db97c9bfe408819a3cb5c4ab0bfd/07-reflections/representation-lens-fundamentals-2026-05-30.md): retaining the physical named projections rather than a scalar invariant permits the PSD edit comparison. No integral or tournament-spectrum equivalence follows.

The upper bound is now global in scalar fugacity for this restricted pair. The open Erdős problem is not solved.
