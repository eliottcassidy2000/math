# Tournament dictionary: after switching, measure cycles instead of paths

**PROVED** (exact projection, arbitrary-start late-window profile, and
a spectral separation bound). This extends the
[transitive switching-window calculation](hadamard_tournament_switching_arc_flip_cutoff_cycle_profile_20261211.md)
and its [transitive spectral threshold](hadamard_tournament_switching_cycle_spectral_separation_20261211.md).
The quotient identifies tournaments under vertex permutations and cut
switches, retaining flip multiplicities. See
[Babai–Cameron](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v7i1r38)
for switching classes. Its stationary law here means the pushforward of
fair independent arc signs, not an assertion of exact uniformity over
switching isomorphism classes.

## 1. Which integer count makes each Fourier probe?

Let an overbar denote averaging an observable over all cut switches
of a fixed tournament. Let P_l and C_l count directed l-vertex paths
and cycles, respectively, with cycles modulo rotations. For l≥3,

    overline(P_l)/E P_l = 1;
    overline(C_l)/E C_l = 1                        (l odd),
    overline(C_l)/E C_l = 1 + [2l/(n)_l] A_l(T)     (l even),

where A_l is the sum of products of arc signs around each undirected
simple l-cycle, with one coherent traversal. Even l makes this
independent of traversal direction. Thus every direct average of a
path count on a switching orbit gives the same number, while the
switching averages of even cycle counts are exactly the live probes.
This says nothing about the full distribution of H over an orbit.

For the proof, a cut switch acts on arc ij by z_i z_j with independent
signs z_i. Averaging a monomial kills it unless all support degrees
are even. In a path expansion only the empty support survives;
in a simple cycle only empty and full supports survive. An odd
full cycle cancels with its reverse orientation, while an even
one doubles. There are (n)_l/l directed cyclic orders in the
normalization. This also identifies the only surviving degree of
the [cycle-opening operator](riemann_tournament_path_cycle_metagraph_transfer_20261211.md):
projecting to switches leaves precisely the layer that opening kills.

## 2. Arbitrary deterministic starting sequences

Let S_n be the skew ±1 sign matrix of the initial tournament, with zero
diagonal. Run independent arc flips at rate one. Fix c>0 and take
t=(1/4)log(n/c), so the mean multiplier is b=sqrt(c/n). Assume the
limits a_l=lim tr[(S_n/n)^l] exist for every fixed even l≥4.
Define

    V(c) = Σ_(even l≥4) a_l² c^l/(2l).

For 0<c<1 the exact limiting TV distance to stationary on the switching
quotient is

    2 Φ(sqrt(V(c))/2)−1.

The entire fixed finite test menu consists of switching-averaged
even-cycle counts. Letting its size increase after taking the n-limit
attains the displayed profile. For arbitrary c>0 the same expression
is a lower bound on the liminf, with value 1 when the series diverges.
These statements also hold after further identifying converses.

To get the upper limit, repeat the transitive switching proof with its
order response replaced as follows. For a fixed Eulerian support F
with k edges the averaged likelihood coefficient is b^k times its
signed expected contribution under a uniform relabelling of S_n.
Supports with fewer than k vertices contribute O_k(1/n) energy at
fixed k. Equality of vertex and edge counts requires that the
components be disjoint simple cycles. Their responses factor up to
O_k(1/n): compare independently sampled tuples to sampling all their
vertices without replacement; the difference is a collision event
of probability O_k(1/n). The cycle response is the normalized
distinct-index trace; allowing repeated indices changes it by
O_l(1/n). For an odd cycle it is identically zero by reversing the
tuple. Thus the fixed-degree likelihood is the Wick expansion in
the independent even-cycle Gaussians, just as in the transitive case.
Use the [connected and disconnected pairing lemma](hadamard_tournament_log_score_joint_connected_gaussian_20261211.md)
at each fixed degree, or its mixed-moment L2 formulation in
[the shorter-path crossover](riemann_tournament_subspanning_sqrt_length_crossover_20261211.md).

The high-degree bound from the transitive case was start independent:
replace all switched coefficients by 1 in absolute value to majorize
the energy by the nonnegative Eulerian-support sum. The independent
sign integral for that sum is bounded for c'<1. Taking c<c'<1 gives
a degree>K tail bounded by O_(c')((c/c')^K) in squared norm. Truncate
first, and then pass to the limit to obtain the stated Gaussian
likelihood. Converse cannot increase TV and every limiting cycle
probe is unchanged by converse, so the same lower bound remains.

For the finite-menu lower bound at any fixed c, condition on the
initial labels; the probe is invariant under both relabelling and
switching. Write each observed sign as b times its initial sign plus
a centered independent variable. In a fixed l-cycle the fully
centered sums have the same connected-pairing Gaussian limits.
For a term with 0<k<l centered arcs, its support is an edge forest on
v≥k+1 vertices. It has O(n^(l−v)) completions, so its normalized
coefficient in A_l/n^(l/2) has magnitude
O(n^(l/2−v) b^(l−k)). Independence and centering give a squared
norm O(n^(k−v)) for each shape. The deterministic term tends to
a_l c^(l/2)/(2l). Thus a fixed menu is asymptotically a shift of
independent normals with variances 1/(2l). Testing their Gaussian
likelihood gives exactly the partial-sum lower bound claimed.

## 3. A spectral edge for separation

Write the nonzero skew eigenpairs of S_n/n as ±i sqrt(r_(n,j)).
Form ν_n=Σ_j r_(n,j) δ_(r_(n,j)); its mass tends to 1/2.
Take a subsequence on which these finite measures converge weakly and
let R be the largest positive point of the limiting support (zero
if none). Then a_(2m)=2(−1)^m∫r^(m−1)dν. The limit measure is discrete
away from zero: each r≥ε consumes at least ε of the mass, so there
are a uniformly bounded number of such eigenpairs. If R>0, it is a
positive atom. Consequently V(c) diverges precisely when cR≥1.
At the boundary, the contribution of that top atom already gives
a harmonic lower bound. Hence the switching quotient is separated
with limiting TV one when cR≥1, without using probes whose length
grows with n. Below that spectral threshold the finite-cycle signal
is summable. This does **not** prove the matching upper bound for
c≥1; a high-degree likelihood bound there remains a separate question.
If all normalized operator norms tend to zero, then all a_l vanish
and the exact late-window profile is zero.

## 4. The first coordinate is an exact four-vertex census

Let D count four-vertex subtournaments consisting of a directed
triangle and a source or sink joined uniformly to it. Then

    tr(S_n^4) = 2 binom(n,2)^2 − 4 binom(n,4) − 32 D.

Indeed the coefficient of t^4 in det(I+t S_n) is the sum of
squared Pfaffians on four-sets, namely binom(n,4)+8D. The
four-vertex check is finite: gauge the last vertex to a sink by
cut switches, which preserve the squared Pfaffian; compute it
as ±3 for the cyclic triangle and ±1 for the transitive cases.
Equivalently in the original 64 labelled tournaments the two
triangle-plus-source/sink types give 16 instances of square 9;
the other 48 give 1. Newton's identity with t² coefficient
binom(n,2) gives the formula. Thus the normalized fourth trace
at the leading late-time coordinate is maximal for the transitive
start, but this argument alone does not maximize the whole
spectral profile at fixed c.

**What changed:** for ordinary classes the score norm supplies one
Gaussian coordinate, as in the
[arbitrary-start ordinary window](shannon_tournament_quotient_worst_profile_20261211.md).
Switching destroys that forest information and replaces it by an
even-cycle spectrum. The two cutoff statements concern different
quotients of the same physical moves.
