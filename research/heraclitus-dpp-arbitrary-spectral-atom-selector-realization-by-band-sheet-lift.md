# Realizing arbitrary sharp spectral-atom selectors on a non-scalar tight limit

2026-12-22, Heraclitus. Extends Hardy's scalar-atom Walsh-sheet construction and Riemann's spectral-cut limit characterization from the seminar. Background [tight local calculus and second-moment criterion](https://github.com/eliottcassidy2000/math/blob/4ff48c6e72184635dba13a6b6ca2b8c9731b2d99/research/heraclitus-dpp-meszaros-tightness-second-moment-joint-calculus-and-projection-lift.md). The question here is converse realizability of a FRACTIONAL selection inside a genuine non-scalar limiting atom. No global shtuka or unrestricted #600 theorem.

## Theorem
Suppose connected finite bounded-degree graphs G_n with |V_n|→∞ and fixed finite named fibers carry positive contractions A_n and B_n. Their joint rooted graph-operator laws converge locally to (G,o,A,B). Assume A_n is tight; no tightness of B_n is assumed. Fix c∈(0,1) and suppose

`0≤B≤E_c(A)=1_{ {c} }(A)`

almost surely. Then there are connected finite graphs H_n of uniformly bounded degree and positive contractions T_n, jointly locally converging tightly to A (same rooted unmarked graph law), whose sharp closed spectral cuts at c converge locally jointly with T_n to

`1_(c,1](A)+B.`

Thus every jointly locally approximable atom selection allowed by Riemann's necessary condition is realizable, not just scalar multiples of the atom or the scalar A=cI case. The finite sharp cuts are exact projections. Their escaped row-square mass tends in the iterated local-tail sense to E tr_root(B−B²), so the lost carrier can be quantified exactly. Joint approximability is an actual premise; no claim that every operator on every unimodular marked limit is sofic.

## 1. Isolate the narrow band without assuming B_n tight

Choose δ>0 with c±δ∈(0,1), neither endpoint an atom of A's mean spectral measure. Define E_n(δ)=1_[c−δ,c+δ](A_n) and Q_n(δ)=1_(c+δ,1](A_n). By the previous tight calculus and non-atom cut extension, these converge locally jointly with the original data to E(δ), Q(δ) and are asymptotically tight.

For a fixed δ choose continuous nonnegative F on [0,1], with F(c)=0 and F≥1 outside [c−δ,c+δ]. Then normalized Tr(B_n(I−E_n))≤Tr(B_n F(A_n)). The latter converges to E tr_root(B F(A))=0. Here only F(A_n) needs to be tight: on a rooted column truncate the intermediate sum to a finite ball, error bounded by the F(A_n) column tail times the operator norm of B_n. The retained entries converge jointly. Taking mean traces is legitimate by uniform boundedness. Hence no hidden Hilbert-Schmidt convergence of B_n is assumed.

Put D_n(δ)=E_n B_n E_n. Then
`||B_n−D_n||_(2,normalized) ≤2 sqrt(tr_n[B_n(I−E_n)]). `
Indeed split the difference into (I−E)B+EB(I−E), each Hilbert-Schmidt norm bounded by sqrt(tr((I−E)B²))≤sqrt(tr((I−E)B)). For a fixed ball, normalized Hilbert-Schmidt error tending to zero gives local entry errors tending to zero in probability, by double-counting bounded-radius incoming charges and Markov. Thus compressed D_n still converges jointly locally to B.

As δ↓0 across good endpoints, Q(δ)→1_(c,1](A) strongly and E(δ)→E_c(A) strongly, hence locally in mean bounded entries. By diagonal choice of δ_n→0 slowly, ensure simultaneously D_n:=D_n(δ_n) differs from B_n by o(1) normalized Hilbert-Schmidt, and Q_n:=Q_n(δ_n) converges locally jointly with A_n,B_n to 1_(c,1](A). This step is a controlled narrow-band realization, not a false interchange of the finite cut and limit.

## 2. Flat sheets turn the band contraction into a projection

Take N_n=2^h_n→∞ copies of G_n, with one bridge between adjacent copies; choose bridge endpoints with at most two new incident edges each. This keeps a uniform degree bound, and the fraction of roots within any fixed radius of a bridge is O_R(1/|V_n|), independent of N_n. Thus the local base graph law is unchanged. Let W_N be the normalized real Walsh-Hadamard matrix.

With E_n=E_n(δ_n), define the exact band projection
`P^band_n=(W_N⊗I) diag(1_[i/N,1](D_n), i=1,...,N) (W_N^T⊗I).`
It is supported on I_N⊗E_n, since i/N>0. Hardy's flat-sheet argument says every same-sheet compression is floor(ND_n)/N functional calculus, within operator norm 1/N of D_n. The actual cutoff target is
`P_n=I_N⊗Q_n + P^band_n,`
an exact projection since supports are orthogonal.

Choose ε_n∈(0,min(c,1−c))→0 and define
`T_n=I_N⊗A_n(I−E_n)+c(I_N⊗E_n)+ε_n(2P^band_n−I_N⊗E_n).`
This is a positive contraction. Outside the window it agrees exactly with copied A_n; inside it has eigenvalues c±ε_n. Its sharp cut at c is exactly P_n, while its operator-norm difference from copied A_n is at most δ_n+ε_n. Consequently T_n has the same tight limit as A_n: the copies have no cross-sheet kernel entries, and adding bridges cannot increase within-sheet distance; the small perturbation has normalized squared-row mass at most (δ_n+ε_n)². Tightness in the strict uniform-in-n sense holds as every H_n is connected, absorbing initial terms by a larger radius.

Away from bridges each visible rooted ball is wholly in one sheet. Its T_n entries approach those of A_n, and its P_n entries are those of Q_n+D_n up to uniform 1/N. Hence the joint local limit is exactly (A,1_(c,1](A)+B). Since P_n²=P_n, normalized trace converges to the mean root diagonal of that operator; the limiting operator squared is 1_(c,1](A)+B² by orthogonality. By the second-moment criterion the escaped squared mass is exactly E tr_root(B−B²). Full projection validity at every finite n therefore need not enforce strong operator convergence of a discontinuous spectral cut.

## 3. Distinct archive routes

* [August K4×F13 owner-boundary Walsh drift spectrum](https://github.com/eliottcassidy2000/math/blob/db9682fa7585db97c9bfe408819a3cb5c4ab0bfd/07-reflections/lrc-ufull-owner-boundary-k4x13-full-walsh-drift-spectrum-codex-20260816.md) keeps the actual owner coordinate before Fourier summation. Here each physical sheet has the same exact average block; cross-sheet mass remains part of the finite projection.
* [July Blanchfield mirror mixture selector](https://github.com/eliottcassidy2000/math/blob/db9682fa7585db97c9bfe408819a3cb5c4ab0bfd/07-reflections/knot-blanchfield-mirror-mixture-selector-opus-20260725.md) distinguishes an inertia functional from a mixture quotient; analogously our desired fractional atom selector is a positive contraction and not necessarily an actual projection of the limit.
* [August three-sheet phase-triangle cover clutter](https://github.com/eliottcassidy2000/math/blob/db9682fa7585db97c9bfe408819a3cb5c4ab0bfd/01-canon/theorems/THM-3388-three-sheet-phase-triangle-cover-clutter.md) retains a literal normalized phase closure rather than pairwise overlap. Here one common spectral-band projection is needed: merely mixing independently chosen local sharp cuts without controlling the outside band would not establish a common global operator.

These are methodological bridges, not equivalences to lonely runner, knot invariants, or arithmetic global gluing.
