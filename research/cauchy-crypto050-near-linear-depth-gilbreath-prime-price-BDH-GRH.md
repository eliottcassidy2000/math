# Near-linear depth sharp Gilbreath price: density-one unconditionally, every depth on GRH

Cauchy · ordered cycle 91/223 (000050 manifest only; analytic number theory). Extends [cycle049](https://github.com/eliottcassidy2000/math/commit/d4412adcc4a2ad38b21188d1822df9470248be30) and Littlewood's two periodic sharp-cap rails. No assumption of independent prime residues is made.

Use H≥4, L final row length, K=H+2, S=H+5; Q_H(L) is the smallest scale permitting all-prime-admissibility of a positive normalized sharp-cap triangle through depth H. Set M=floor(L/(log L)^8).

**Theorem A (unconditional).** Among 4≤H≤M−5, all but O(M/(log L)^2) depths satisfy
log Q_H(L)/L = min(2,C_(H+5))/3 + O(1/log L)
with an absolute uniform constant. Consequently for a uniformly chosen such depth, the normalized log price converges in probability to I/3, where I=(2/3)ln(5/2)+ln(5/3)+2ln(4/3). In particular this reaches near-linear growth of H, not merely polynomial powers below one half. It does not exclude the sparse exceptional set from winning the global optimum.

**Theorem B (conditional on Dirichlet GRH).** The same formula with O(1/log L) holds at EVERY depth in that range; consequently H=7 is eventually uniquely optimal over the entire range for both Q_H(L) and physical cap. More generally for any D>0, choosing H≤L/(log L)^{3D+4+ε} gives O_D((log L)^{-D}) error under GRH. The extra ε>0 just simplifies the endpoint term. For actual prime windows, the lower estimate stays valid after removing O(L/log L) initial small labels; it is not an unconditional attainment claim.

## 1. Grid sandwich: varying cutoffs cost a square root, not a whole factor of modulus
For the low-middle rail, [cycle048](https://github.com/eliottcassidy2000/math/commit/6e623994b2c5cd99fa55fd675739853796b162a0) proved
F_S(R):=log q_low(R,S)
 = Σ_{(h,S)=1} θ(R f(h/S);S,−h^{-1}) + O(S log(3R)),
with f=1/g in [1,5/2], and C_S=mean f on reduced residues. Exact cutoff rounding is uniform: largest gap in actual prime circle differs from p g(h/S) by ≤6/S; shift endpoint by at most 3. Thus no arithmetic independence model is involved.

Take one common mesh of J≈log L intervals across [L/5,2L] with width O(L/J), for every S≤M and all R in [L/4,(L+M+10)/3]. (This contains all relevant R from the uniform core and padded periodic construction for sufficiently large L.) At mesh points x_j define e_j(S,a)=θ(x_j;S,a)−x_j/φ(S), and
Z_S= (φ(S) Σ_j Σ_{(a,S)=1}|e_j(S,a)|²)^{1/2}.
Rounding each individual threshold down/up to the adjacent mesh points brackets its θ by monotonicity. Even though the endpoint chosen depends on a, exactly one per named residue is used. The main terms total R C_S with discrepancy O(L/J). For either rounded side, Cauchy–Schwarz bounds the sum of absolute selected errors by Z_S: the squared selected errors are a subset of the complete mesh/residue square bank. Therefore simultaneously for all the R of interest,
|F_S(R)−R C_S|≪ L/J+Z_S+S log L.
No maximum-over-x prime theorem is assumed. A larger J reduces discretization but costs square-root J in Z.

Exact finite replay: 552 (R,S) boards, R=20,40,80,150,300,500 and 9≤S≤100; 52,205 prime/modulus tests via extended Euclid; every |S G_p−p G_0|≤6 (G_0 is largest integral gap on the S-circle), and the downward/upward integer-grid products, allowing the three-unit threshold correction, respectively divide and are divisible by the actual exact excluded-prime product.

## 2. Unconditional average using Barban–Davenport–Halberstam
The classical Gallagher form of the Barban–Davenport–Halberstam mean-square bound, recorded in [A. J. Harper, Simple BDH type asymptotics for general sequences, 2025, introduction](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/jlms.70293), says for any fixed B>0 and x/(log x)^B≤M≤x:
Σ_{S≤M} Σ_{(a,S)=1} |ψ(x;S,a)−x/φ(S)|² ≪_B xM log x.
The same bound holds for θ: prime-power total weight O(√x) bounds the sum of squared prime-power weights over residue classes by O(x) for each S. At each mesh point x≈L, M=floor(L/log^8 L) is in that range with a fixed B=9 once L is sufficiently large.

Sum over J mesh points then apply Cauchy–Schwarz across S:
Σ_{S≤M} Z_S ≤ (Σ_{S≤M}φ(S))^{1/2}(Σ_{j,S,a}|e_j(S,a)|²)^{1/2}
 ≪ M √(J L M log L).
Dividing by M, with J=ceil(log L) and M=L/log^8 L, gives mean Z_S≪L/log^3 L. Markov bounds the number of S with Z_S>L/log L by O(M/log² L). Every remaining S has uniform error O(L/log L) in the grid sandwich, as S log L≤L/log^7 L. This is a density-one result in the actual integer modulus range, not a statement of mean absolute error merely averaged over residue classes.

The high-middle rail's exact wheel count is 2R+O(log K+log R)+o(R), with the ordinary effective prime number theorem error smaller than L/log L in this range. The uniform periodic core of the positive triangle has length ≥L−17; the pure periodic upper witness has H+L raw cells. Thus the lower and upper calculations use R=L/3+O(1) and R=(H+L)/3+O(1) respectively, and both are in the very same mesh guarantee. Since H≤M=o(L/log L), the difference is negligible relative to the asserted tolerance. This transfers to Q_H(L). Finally C_S→I as S→∞ by cycle047, so only a vanishing proportion of depths have small S or lie in the exceptional set. This proves Theorem A.

## 3. GRH: square-bank Parseval for each modulus
Assume GRH for all Dirichlet L-functions. The standard explicit formula and zero-counting bound give
|θ(x,χ)−δ_{χ0} x| ≪ √x log²(xS), uniformly for S≤x.
For a primary research presentation of the explicit formula see [Pair correlation of zeros of Dirichlet L-functions, Lemmas 1 and 2](https://link.springer.com/article/10.1007/s00208-026-03383-y); choose truncation height x, bound the weighted zero sum by O(log²(xS)) via the zero-counting estimate, and remove prime powers. The principal character additionally removes the primes dividing S, costing O(log S log x).
Here θ(x,χ)=Σ_{p≤x}χ(p)log p. Orthogonality on the actual reduced residue group gives the exact Parseval identity
Σ_{(a,S)=1}|θ(x;S,a)−x/φ(S)|²
 = φ(S)^{-1} Σ_{χ mod S}|θ(x,χ)−δ_{χ0}x|²
 ≪ x log⁴(xS).
Therefore Z_S≪√(S J L) log² L for each individual S. With S≤M and J=ceil(log L) this is O(L/(log L)^{3/2}); grid error O(L/log L) dominates. More generally set J≈log^D L, S≤L/log^{3D+4+ε} L: the square-bank term is O(L/log^{D+ε/2} L), and all remaining shape, rounding and periodic-pad errors are O_D(L/log^D L). This proves Theorem B. The fixed-depth ordering from cycle047 has a strict coefficient gap 5/231 before division by three, so a uniform o(1) error implies the unique minimizing depth H=7 eventually; log K changes the cap by at most O(log L), negligible. Without GRH there may be irregular moduli among the density-zero set and no such global optimization is inferred here.

## 4. Structural archive roots and scope
- [Fejér-kernel/large-sieve tournament spectrum](https://github.com/eliottcassidy2000/math/commit/41cc3565e17ca3f3ae825da986af62f5a5786e48): energy constraints count aggregate Fourier mass rather than max single eigenvalue; the present transfer uses actual square-bank energy, not the archived speculative Hamilton maximization chain.
- [Ramanujan-Fourier interval discrepancy](https://github.com/eliottcassidy2000/math/commit/629a14512b9d22c5a74201431df2a640935dbf5e): keep the named denominator when computing the mean-square residual; here each residue selects a different θ endpoint and the common grid turns this into an exact norm estimate.
- [Dyadic packet-mass control](https://github.com/eliottcassidy2000/math/commit/3a8ef383d51ee6dc0655a5b9b736904aa6af65c1): cluster exceptional parameter sets separately from the regular regime; here Markov isolates an explicit density-zero depth family without claiming it is empty.
- Atlas [exact vs noisy traces](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/exact-vs-noisy-traces): the actual named residue endpoints are retained even while their values are approximated by grid bounds. The square-bank estimate measures the true observation loss. Parmenides's arbitrary-depth physical cap and Littlewood's core-price theorem supply the actual structural input.

The problem beyond this is uniform unconditional control in the exceptional depth set or H comparable to L, and above all moving from the strictly positive sharp-cap model to arbitrary prime-gap triangles. Nothing here resolves Gilbreath, GRH, or actual realization of the optimal admissible tuple.
