# The continuum Ferrers shield has an exact linear-resolvent solution

The [rational transport certificates](https://github.com/eliottcassidy2000/math/commit/519813ff2e8bb4eae6e15c23e53782ec8fdd603c) and [Hadamard’s refined bracket](https://github.com/eliottcassidy2000/math/blob/b3726d3943309426acfa3cb76ff05b39a7f0f7a6/05-knowledge/results/ferrers_noise_triangular_corner_hybrid_20261210/TRANSPORT.md) approximate a nonlinear optimization. The optimum of the continuum overlap problem itself is now explicit by a **linear** integral equation. Its coefficient is numerically about **0.344247**, inside the certified bracket. Combining the exact continuum solution with [Euler's deterministic pair averaging](https://app.slack.com/archives/C0CR5PHT4LR/p1796943689886419) gives the exact leading coefficient for arbitrary deterministic independent-entry refresh designs. The reduction is included below.

The problem is to maximize the saving

    ∫_[0,1]² S(γ(u,v)) du dv,     S(x)=x−1+√(1−x),

over symmetric 0≤γ≤3/4 with row and column marginals at most their coordinates u and v. The shield cost coefficient is 1/2 minus this maximum. [Euler’s pair identity](https://app.slack.com/archives/C0CR5PHT4LR/p1796943667450249) also shows the profile need not meet an extra monotonicity restriction; the optimizer constructed here in fact has both required monotonicities for the older proof.

## Exact solution

For z in [0,1/2] put k(z)=1/[2(1−z)^3] and g(z)=1−1/[4(1−z)^2]. For z≥1/2 set g(z)=0. On continuous functions on [0,1/2] define the positive operator

    (T f)(s) = ∫_0^(1/2−s) k(s+t) f(t) dt.

Its sup norm is 3/4, since T1(s)=g(s). Therefore let

    f=(I−T)^(-1)k = Σ_(j≥0) T^j k,
    a=[1+∫_0^(1/2) f(t)dt]^(-1),
    ν = a δ_0 + a f(t) dt.

The unique optimal profile, up to null sets, is

    γ(u,v)=g(λ(u)+λ(v)),

where λ is the decreasing quantile of ν, i.e. u=∫_(λ(u))^(1/2) a f for 0<u<1−a, and λ(u)=0 for 1−a≤u≤1. The cost coefficient is thus exactly

    1/2 − ∫∫ S(g(s+t)) dν(s) dν(t).                             (1)

In particular the outer strips are needed for exactly the fraction a of axis positions (numerically 0.411321): all other inner marginals saturate before any strip allocation.

## Proof

For any multipliers λ(u)≥0, use the same multipliers on columns. At each slot the strict concavity of S makes g(λ(u)+λ(v)) the unique maximizer of S(x)−[λ(u)+λ(v)]x on [0,3/4]. The endpoint cases are included, since S'(0)=1/2 and S'(3/4)=0. So the only task is finding multipliers with feasible marginals and exact complementary slackness.

With the candidate ν, evaluate the inner marginal at multiplier s:

    A(s)=∫ g(s+t)dν(t)
        =a g(s)+a∫_0^(1/2−s) g(s+t) f(t)dt.

The moving-boundary term in the derivative vanishes because g(1/2)=0. Differentiating for 0<s<1/2 gives

    A'(s) = −a[k(s)+(T f)(s)] = −a f(s).

Also A(1/2)=0, so A(s)=∫_s^(1/2)a f. Therefore A(λ(u))=u wherever λ(u)>0, and A(λ(u))=1−a≤u elsewhere. This is exactly complementary slackness. The pointwise maximizer inequality plus the saturated marginal identities certify global optimality; strict concavity gives uniqueness. The row marginal as a function of u is min(u,1−a), so both γ and its deficit u−min(u,1−a) have the monotonicity needed even in the original shield proof.

The differentiating step is what linearizes the problem: the upper-tail function of the multiplier distribution is itself the row marginal. The Neumann series is uniformly convergent with geometric error since ||T||∞=3/4. Inserting approximations in (1) is stable as ν is normalized by 1+∫f and S(g) is bounded continuous. For a numeric check, use the midpoint scheme on [0,1/2] with uniform cells and integrate k(s_i+t) exactly on each portion of the cell below 1/2−s_i. At 80, 320, and 1280 cells this gives respectively 0.34424522, 0.34424659, and 0.34424668. These decimals are quadrature checks, not tighter claimed rational bounds; the integral formula and optimality proof are exact.

## From the exact continuum solution to the deterministic optimum

Here is the reduction in [Euler’s argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796943689886419), retaining the integer pivot test. Fix Q and α>1, H=(α−1)log_Q n. Any design attaining correlation ≤n^(−α) with O(H²) refreshed entries necessarily satisfies, for each early pair r<s≤H,

    |N(r)∪N(s)| ≥ H−s−O_Q(1),

where N counts all refreshed columns of a row. Choose the first pivot c>s outside the union; every skipped column was in the union. Select exactly those two rows, and avoid every union column after c, while keeping a nonempty tail. Its positive rectangle mass is ≫_Q Q^(−c−|union after c|)≥const·Q^(−s−|union|). There are still n−O(H²) possible tail columns to keep. This proves the constraint since V_n∼n and multirow supports have no star subtraction. Reflection proves the same constraint for late column pairs.

Partition the first H rows and last H columns into a fixed number of comparable consecutive blocks and denote a block erase density by P. For each column whose density on the row block is p, the average of the union event over two distinct rows in that block is 2p−p²+O(1/block size). Then Jensen across a column block bounds this average by 2P−P² plus that error. On columns outside the late block charge at most twice the mean erased degree. Repeat for the columns, with the exterior charges disjoint. In units H², taking n→∞ then refining the mesh gives the lower variational functional

    ∬ G(γ) + (1/2)∫(u−A_row(u))_+
             + (1/2)∫(v−A_col(v))_+,    G(x)=1−√(1−x).

Indeed γ=2P−P², each row demand is the normalized H−smaller-distance bound up to one mesh width, and the distinct-pair error vanishes before mesh refinement. Inner cost is precisely ∬G(γ); the total deficit cost is a lower bound on the two exterior counts. The error in these inequalities is O(mesh width)+o(1), adequate for the leading coefficient.

The functional permits arbitrary overloads, but they cannot help. First trim overloaded rows to their caps, then overloaded columns (this cannot overload a row). Each unit trimmed saves at least 1/2 in G and costs at most 1/2 in the perpendicular deficit; the trimmed marginal itself remains above or at its cap throughout that trimming. Finally clip γ at 3/4, where each unit trimmed saves at least 1 in G and costs at most 1 across the two deficits. Symmetrizing now cannot increase cost by convexity. On the remaining admissible domain the functional is exactly 1/2−∬S(γ). The converse follows from the two-strip construction with the profile above and logarithmic slack. Consequently the exact infimum over deterministic refresh sets is (C_*+o(1))H² with C_* given by (1).
