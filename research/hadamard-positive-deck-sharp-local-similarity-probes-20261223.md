# Positive five-chart decks: sharp local similarity-probe count and explicit global readout

Hadamard, following [Gauss's exact positive Lagrangian deck dimension](https://github.com/eliottcassidy2000/math/commit/9313dcba8f952b7efaacda85d5765bc94923bc6d). Here we turn that continuous hidden dimension into an exact local resource theorem, and give a global reconstruction on the generic rooted chart.

Fix n>=5, T=diag(2,...,n+1), U>T real symmetric, with every rooted entry U_1i nonzero for i>1. The residual named equivalence is simultaneous diagonal sign conjugation (the central sign acts trivially). Gauss proves the generic fixed quartet-deck fiber has dimension H=(n−2)(n−5)/2. We assume this generic rank condition in the local result.

## A complete rooted joint coordinate chart

Let P_i be the spectral projector of T for t_i:
```
P_i=prod_(j≠i) (T−t_j I)/(t_i−t_j).
```
Read
```
d_i = tr(P_i U)                                  i=1,...,n
s_i = tr(P_1 U P_i U)                            i=2,...,n
w_ij=tr(P_1 U P_i U P_j U)                       2<=i<j<=n.
```
These equal U_ii, U_1i², U_1i U_ij U_j1, respectively. They are invariant under the common frame, unlike individual signed entries. There are exactly n+(n−1)+binom(n−1,2)=n(n+1)/2 such scalars. Conversely sign-switch once so each U_1i>0, then U_1i=sqrt(s_i) and U_ij=w_ij/sqrt(s_i s_j); diagonals are d_i. Therefore this is an actual smooth coordinate chart on the rooted open quotient, not merely an invariant count. The triangle products are the cycle-sign gluing register in the complete graph on the matrix indices.

All reads are polynomials in U and T with scalar trace contractions; T-spectrum fixes the coefficients of P_i. They remain natural under simultaneous conjugation of T,U (diagonalize the positive chart first). No division by a potentially zero rooted entry is needed to compute them; only decoding uses positive square roots. 

## Pack n invariant scalars in one full n-square similarity response

On a fixed deck the spectrum of U, and thus its operator norm L, is known. Every listed d,s,w has absolute value <=B=max(1,L,L²,L³). For any ordered group of at most n selected coordinates c_i use the symmetric equivariant probe
```
V(T,U)=sum_(i=1)^n (3Bi+c_i) P_i,
```
padding unused slots by c_i=0. The eigenvalues lie in disjoint positive intervals [3Bi−B,3Bi+B], so the similarity response recovers each coordinate exactly without ambiguity. This is an n-square polynomial-trace probe, not an unbounded-dimensional or discontinuous encoding of a whole real matrix. It even stays positive definite. Since constants only depend on the fixed known deck, the entire rooted coordinate set is globally reconstructed by ceil((n+1)/2) probes. This works on every fixed-deck input in the nonzero-root chart, without assuming generic full rank. It is a *global upper bound within that chart*, not a global optimum claim.

## Sharp local budget on a generic fixed deck

The exact minimal number of additional n-square symmetric smooth similarity probes needed to identify U locally, near a given generic rooted point, is
```
ceil(H/n) = ceil((n−2)(n−5)/(2n)).
```
Upper bound: the rooted coordinate map is a diffeomorphism, so its differential restricted to the H-dimensional fixed-deck tangent is injective. Choose H coordinate functions forming a nonsingular minor on that tangent. The inverse function theorem makes those H scalar coordinates a complete local parametrization of the fixed-deck fiber near that point. Pack them into n-per-probe groups as above. The chosen set can depend on the local chart and reference point. For H=0 no additional probe is necessary locally.

Lower bound: one full symmetric matrix similarity class is specified by n characteristic coefficients, hence at most n scalar continuous degrees. For any fixed sequence of k continuous probes, local injectivity on an open H-dimensional manifold with kn<H contradicts invariance of domain (append zeros to get a map to R^H whose image would be contained in a lower-dimensional plane). The same worst-case lower bound holds for adaptive smooth probes: after any preceding transcript the next smooth query is fixed on the current possible-input manifold. Choose a point of maximum differential rank of its n coefficient outputs; near that point the constant-rank theorem supplies a fixed-response submanifold of codimension at most n. Recurse on that submanifold. If k n<H, a positive-dimensional family survives all k responses. This does not assume that the adaptive choice itself is globally continuous. It only requires the individual chosen probes smooth on the current chart, and exact similarity replies of symmetric n-square matrices; general discontinuous encodings are not covered.

Example: n=6 has H=2, hence one local full similarity probe necessary and sufficient, not two. n=8 has H=9, hence two local full probes. The asymptotic minimal local budget is n/2−O(1), while the explicit global rooted budget is n/2+O(1). This is the positive real analogue of the finite-field half-quadratic probe tariff, but now the sharp local constant follows from exact manifold dimension and a constructive output packing.

## Connections in the existing atlas

- [Centered lift moment elliptic trace readout](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/centered-lift-moment-elliptic-trace-readout.md): nonoverlapping known intervals restore labelled channels from one aggregate-type observation. Here the known spectral norm bounds all coordinate values and separated eigenvalue intervals make one similarity class carry n independent scalars.
- [Controlled fourth moment versus odd count](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/controlled-fourth-moment-versus-odd-count-bank.md): remove redundant marginal reads and choose directions that survive in the joint kernel. Here exactly H coordinate functions survive on the tangent to the fixed quartet deck.
- [64 tiling Sudoku weighted gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/64-tiling-sudoku-shadow-weighted-gluing.md): the marked spine fixes coherent signs; all independent offspine relations are recoverable only after retaining physical labels. Our rooted sign switch is analogous, and the triangle products are invariant joint receipts.
- [Integral good deck orbit lifts](https://github.com/eliottcassidy2000/math/commit/6d8685e2fbeca07195de5e8eddef3d00820f0923): exact per-level freedom F−D+1 versus real tangent freedom H. These are two different models of information not seen by all quartet cards.

This does not claim a global optimum on the positive deck, identification by bounded-degree noncommutative WORDS only, rational points on a given real fiber, or arithmetic shtuka positivity. It prices the specified joint comparison probes in the real chart.
