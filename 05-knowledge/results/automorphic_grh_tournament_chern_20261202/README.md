# A fixed-height GRH encoding by tournament gains and top Chern classes

2026-12-02. Exact reduction under the analytic hypotheses of the supplied local-coherence argument. No proof of GRH or Marcus–de Oliveira. This builds on the [one-arc gain theorem](../path_cycle_arc_gain_spectra_20261202/README.md), [local coherence of path probes](../tournament_local_coherence_energy_20261202/README.md), and earlier [Hecke twist selection](../hecke_grh_dyadic_twist_packet_20261130/README.md). For the classical generalized Li setting see [Lagarias](https://aif.centre-mersenne.org/articles/10.5802/aif.2311/). The Chern construction borrows the logic of the user's convex-fibre reformulation of the [Marcus–de Oliveira problem](https://www.mdpi.com/2227-7390/13/5/711), not the determinant inequality.

## One height suffices if one retains a short block of indices

Fix π, a>1, and a real height τ; one can take a=2, τ=0 for all π. Use A=a+iτ and d=2a−1. Write g=F'/F for the pole-cleared completion of the supplied argument, and use the coefficients C_n defined there. Then as a germ at z=0,
\[
\sum_{n\ge1} C_n z^{n-1}
=\frac{d}{z}\left[g\left(A+\frac{dz}{1-z}\right)-g(A)\right].
\]
This follows by Taylor expansion and the binomial theorem. The fractional linear map sends the open unit disk bijectively onto Re(s)>1/2. Its transform of a zero ρ is the potential pole z=(ρ−A)/(ρ−A+d)=1/w_ρ. Inside the disk each is a genuine simple pole: the nonzero multiplicity supplies the residue and the map is one-to-one with nonzero derivative. Thus cancellation cannot remove an interior pole even at a single observation height. Equivalently, if there is an off-line zero then by reflection there is an interior pole, the Taylor radius is less than one, and the coefficients cannot stay bounded. When all zeros lie on the line, boundedness follows from the absolutely summable zero expansion and |w_ρ|=1. This proof does not require averaging over τ; it also does not claim that squared magnitudes at a single height converge.

There is a stronger substitute for averaging in the off-line case. Set \(R=\max_\rho|w_\rho|>1\); it is attained by finitely many L distinct zeros, since \(w_\rho\to1\). Let their \(w_\rho/R\) be \(\zeta_1,\ldots,\zeta_L\) on the unit circle, and let their nonzero coefficients in the zero expansion be \(a_1,\ldots,a_L\). The remaining modes are O((R')^n) for some 1≤R'<R by absolute summability and the gap in moduli. Divide the \(j\)-th entry of \((C_n,\ldots,C_{n+L-1})\) by \(R^{n+j-1}\), indexing \(j=0,\ldots,L-1\). Up to exponentially small error this is the Vandermonde matrix \((\zeta_i^j)_{j,i}\) times the vector \((a_i\zeta_i^{n-1})_i\). The matrix is fixed and invertible, and that vector has constant nonzero norm. Therefore
\[
\max_{0\le j<L}|C_{n+j}|=\Theta(R^n).
\]
The width L depends on π and τ; no universal bound or effective preselection is claimed. In particular three successive such blocks give three large entries in a window of length 3L, so deleting any two entries cannot erase all growing signals. This is the temporal analogue of keeping complementary probes on one board. A single entry at every n is not guaranteed: the toy modes 2 and −2 cancel at all odd powers.

## Compile the arithmetic into literal one-arc gains

For each n choose a Gaussian integer \(G_n=u_n+iv_n\) within distance one of \(C_n\). For example approximate \(C_n\) by rational real and imaginary parts to combined error at most 1/4, then round each part to a nearest integer (resolve ties by a fixed rule). A change in any rounding convention within that error budget does not affect the assertions. Input can be the convergent prime/gamma/pole formula at Re A=a>1, or the displayed Taylor germ; no zero list is needed. This is an arithmetic reduction relative to the completion data and controlled numerical approximation, not a uniform effectivity assertion for arbitrary descriptions of π.

Use two ordered one-arc reversals, on separate boards, with signed Hamiltonian-path gains \(2u_n\) and \(2v_n\). The [previous explicit transitive-spine compiler](../path_cycle_arc_gain_spectra_20261202/README.md) gives these gains with a unique Hamiltonian cycle at both ends, including a fixed four-vertex witness for zero. Negative gains reverse the ordering of source and target. For g≠0 its order is \(\lfloor\log_2(|g|+2)\rfloor+4\). Thus a bounded arithmetic signal becomes a sequence of bounded-size tournaments; an off-line zero forces positive linear growth of the maximum board order on some fixed-width sliding block. Precisely, if \(b_n\) is the larger of the two gadget orders, then off the line
\[
\lim_{n\to\infty}n^{-1}\max_{0\le j<L} b_{n+j}=\log_2 R .
\]
Rounding at fixed bounded precision is enough. This is an encoding into *one-arc changes*, not a claim about absolute Hamiltonian heights or the missing counts 7 and 21.

## Chern obstruction for an entire finite prefix

Fix integers B,N≥1. Let \(X=(\mathbb{CP}^1)^N\), \(L=\mathcal O(1,\ldots,1)\). On each factor define
\[
x([v])=\frac{2\operatorname{Re}(\bar v_0v_1)}{\|v\|^2},\qquad
y([v])=\frac{2\operatorname{Im}(\bar v_0v_1)}{\|v\|^2}.
\]
These two coordinates run over the closed unit disk: the remaining sphere coordinate is \((|v_0|^2-|v_1|^2)/\|v\|^2\). Set \(f_n=u_n x+v_n y\) on the n-th factor, where the two integers are read as half-gains of the marked tournament moves. Define a compact incidence space over X by including, independently for each n≤N, a probability vector \(p^{(n)}\) on \(\{-B,0,B\}\) with expected value \(f_n\) at the tested point. Write \(\pi\) for the projection.

The range of \(f_n\) is exactly \([-\sqrt{u_n^2+v_n^2},\sqrt{u_n^2+v_n^2}]\). So the projection is onto exactly when \(|G_n|\le B\) for all n≤N. If onto, there is an explicit continuous section using \(p_0=0\) and \(p_{\pm}=(1\pm f_n/B)/2\). Straight-line interpolation in the fibres retracts the incidence space onto this section. If not onto, the projection factors through a once-punctured X, with vanishing top rational cohomology. With \(h_i\) the hyperplane classes, the equality \(c_1(L)^N=N!h_1\cdots h_N\) proves the exact test
\[
c_1(\pi^*L)^N\ne0\quad\Longleftrightarrow\quad \max_{1\le n\le N}|G_n|\le B.
\]
Consequently the full automorphic GRH in the question is equivalent to: for each π there exists an integer B (allowed to depend on π) such that this top Chern class is nonzero for every finite prefix N, with a=2, τ=0 fixed. Equivalently, for each π the two streams of explicitly compiled tournaments have bounded order. An off-line zero forces each fixed budget to fail at a finite stage, regardless of rounding choices.

This is a finite obstruction read from real tournament moves and a useful logical quantifier (one bound for all prefixes), but topology does not supply the bound. Proving it independently would require new constraints on the arithmetic inputs. The local gap/period phenomenon gives a precise next question: can multiplicative Euler input be preserved by the compiler, so that such constraints become relations between neighboring tournament boards rather than a bound imported from analysis?

Replay: node replay.js checks the signed gain compiler for −80 through 80 against exact subset dynamic programming and illustrates cancellation of two tied modes. It does not test automorphic coefficients or infer analytic claims from computation.
