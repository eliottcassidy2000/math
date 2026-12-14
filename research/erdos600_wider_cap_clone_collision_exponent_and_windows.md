# Erdős #600: an r+1-witness collision law for a wider cap step

Let F_b(n) be the largest edge count on n vertices when every edge has one through b triangles. For fixed integers b and 1≤r<b, write g_(b,r)=F_(b+r)−F_b. For every ε>0, infinitely many n begin a run of
```
Ω_(b,r,ε)(n / D_r(n)),     D_r(n)=(log n)^(1+1/r)(log log n)^(1+1/r+ε)
```
consecutive orders, throughout which the gap is Ω_(b,r,ε)(F_b(n)/D_r(n)). In particular, this is n^(2−o(1)) on those runs via the one-page Behrend lower bound. The case r=1 agrees with the existing adjacent-cap scale; for r≥2 the larger cap increment gives longer windows. This does not assert a result for the individual adjacent gaps or for every sufficiently large order.

## A larger cap tolerates more witness collisions

From a b-capped host at order m clone a uniform k-subset, with each chosen vertex replaced by two independent copies, and put p=k/m. A lifted edge has the original witness count plus the number of its witnesses chosen for cloning. It exceeds b+r only if at least r+1 old witnesses are selected. The probability for any fixed set of r+1 old vertices is (k)_(r+1)/(m)_(r+1)≤p^(r+1), with the event impossible if k<r+1. By a union bound each old edge is offending with probability O_b(p^(r+1)), regardless of its endpoints.

Each offending old edge has at most four lifted versions, with at most 2b triangles through each version. Retain the union of all lifted triangles containing no offending edge. Every retained edge is in at least one such triangle, and has at most b+r triangles in the original blowup, hence also afterward. Every lost edge lay in some triangle through an offending edge (all lifted edges initially lay in triangles). Thus the expected lost edge count is O_b(F_b(m)p^(r+1)). The expected raw edge factor is exactly 1+2p+(k)_2/(m)_2; it differs from (1+p)² by O(p/m). It follows that
```
F_(b+r)(m+k)/(m+k)² ≥ [F_b(m)/m²]·[1−O_b(p^(r+1)+p/m)] .
```
If r≥b no edge can offend; then the sole error here is the endpoint sampling term p/m.

## A monotone shell mesh avoids losing the higher power at boundaries

Write L(t)=log(floor(e^t)²/F_b(floor(e^t))) and ell(t)=log(1+g_(b,r)(floor(e^t))/F_b(floor(e^t))). The clone estimate gives, for small h>0 and large t,
```
L(t)−L(t−h) ≤ ell(t)+O_b(h^(r+1)+e^(−t)).
```
As in the [adjacent-cap boundary ledger](https://github.com/eliottcassidy2000/math/blob/117608bf74386da7b6fd1364ea15a87dda54a3a0/research/ramanujan_erdos600_every_adjacent_cap_square_root_shell_variation_20261214.md), witness-preserving sampling implies |L(t)−L(s)|≪|t−s|+e^(−j) when t,s are near shell j. Set A_h(t)=∫_0^1 L(t−hu) du and E_j=∫_j^(j+1) ell(t)dt. Integrating the clone inequality over shell j gives
```
A_h(j+1)−A_h(j) ≤ E_j/h + O_b(h^r+e^(−j)/h).
```
Do not replace averages by endpoints shell by shell: that would introduce an O(h) error and lose the exponent when r>1. Instead take any positive nonincreasing h_j with Σ(h_j^r+e^(−j)/h_j)<∞. At each shared endpoint j the change from A_(h_(j−1)) to A_(h_j) is O(h_(j−1)−h_j+e^(−j)), summable. The left side therefore telescopes up to a bounded total error. By triangle removal L(t)→∞ for fixed b, and the averages differ from L(t) by O(1). Consequently Σ E_j/h_j=∞.

Take h_j=[j(log j)^(1+εr/(r+1))]^(−1/r). The series of h_j^r converges. Arbitrarily late shells must have E_j≥h_j^(r+1), since otherwise Σ E_j/h_j would converge. The threshold is precisely 1/[j^(1+1/r)(log j)^(1+1/r+ε)]. Some order n in each such shell has g_(b,r)(n)/F_b(n) at least this threshold. Monotonicity of F_(b+r) together with three-vertex sampling for F_b reduces the gap by at most O(kF_b(n)/n) after k forward orders; keep k a small constant times n/D_r(n). This proves the windows.

When r≥b one may instead take a fixed h and use just the summable discretization loss. This recovers ΣE_j=∞ and the longer window scale n/[log n (log log n)^(1+ε)], without claiming that individual gaps between b and 2b inherit the wide-step estimate.

## Structural comparisons

- [Adjacent-cap partial cloning](https://github.com/eliottcassidy2000/math/blob/1c2e78d696d1c06fb73622f6d9de813aa642df1f/research/erdos600_every_adjacent_cap_near_quadratic_gap_subscale_cloning_20261214.md) keeps paired witnesses; this calculation tracks the first forbidden r+1-subset instead.
- [Mixed-radix joint Frobenius cutoffs](https://github.com/eliottcassidy2000/math/blob/9d7c477bdf5478c6ca4cc2ba47e353103906753d/05-knowledge/results/hilbert12_mixed_radix_carry_joint_frobenius_20261210.md) motivate keeping multiple marked witnesses until the joint threshold is exceeded.
- [Collatz annular overlap ledger](https://github.com/eliottcassidy2000/math/blob/793ee363b488c7f88527680966f88f49578ba2a1/05-knowledge/results/collatz_annular_overlap_20261015c.md) supplies the boundary accounting idea: adjacent charges telescope only when the interface is carried along. Here the monotone change of the mesh makes the interface cost summable.
