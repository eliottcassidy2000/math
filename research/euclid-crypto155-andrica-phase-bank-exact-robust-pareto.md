# Exact robust Pareto frontier of a bounded Fourier hole bank (155)

Manifest/title only: 000155-nondeterministic-bp-beyond-nechiporuk, tree 1e6c47ebed00025059e3dc8064d4ef7cc6e43d24. Independent extremal analysis, following [154](https://github.com/eliottcassidy2000/math/commit/a33255ff91bdae417e1fc6d1c5bc9d3e9daf2406) and the peer Andrica Fejer bank.

On the angular circle let 0<=f<=1, f=1 on [-alpha,alpha], 0<alpha<pi/n, n>=2. In 154, zero Fourier modes 1..n-1 forced total mass 2n alpha. Here find an exact continuum of robust budgets between 2alpha and 2n alpha, with unique optimal profiles, and quantitative stability.

Fix 0<beta<=alpha. Define the candidate f_beta by saturating the marked interval of halfwidth alpha and the n-1 other equally spaced intervals of halfwidth beta. Its mass m0*=2alpha+2(n-1)beta. Its named Fourier values for 1<=j<n are REAL:
   m_j*=2[sin(j alpha)-sin(j beta)]/j.
Suppose the data have upper bounds Re(m_j)<=m_j* for every j in that range. Then every feasible f has m0>=m0*, with equality ONLY for f=f_beta almost everywhere. In particular if m_j*>=0 for every j, the same sharp optimum applies to the absolute-value constraints |m_j|<=m_j*. This latter regime includes alpha<=pi/[2(n-1)] (all cos(j t) nonnegative on [beta,alpha]), which contains the relevant very narrow Andrica holes. For the full one-sided regime the values can be negative; those are genuinely signed phase constraints and must not be interpreted as absolute-value radii.

## Proof
Use the exact separating polynomial
   Q_beta(t)=prod_(r=1)^(n-1)(cos beta - cos(t-2pi r/n)).
Its sign is negative on the n-1 secondary intervals and positive on their complement, and the marked primary interval is fixed. Thus int(f-f_beta)Q_beta>=0. The Fourier coefficients q_j=2^(1-n) sin((n-j)beta)/sin(beta), j=0,...,n-1, are all positive. Expanding gives
  0 <= q0(m0-m0*) + 2 sum_(j=1)^(n-1) q_j Re(m_j-m_j*).
By the assumed upper bounds each summand is nonpositive. This yields the claimed sharp lower bound; equality forces sign saturation everywhere away from the marked interval and finite endpoint zeros. Rotating the primary interval multiplies each m_j by its named phase as in 154. At beta=0 the candidate is just the one forced interval, so the same mass minimum and uniqueness hold trivially.

## Quantitative rigidity and sharp square-root loss
For fixed n,alpha,beta>0 as above, define the signed excess
  E = q0(m0-m0*)+2 sum q_j Re(m_j-m_j*) = int |f-f_beta||Q_beta|.
All the zeros of Q_beta are simple because secondary intervals are disjoint and beta>0. Compactness and the finite simple roots give |Q_beta(t)|>=c times angular distance to its zero set, for a constant c>0. Hence for every delta>0,
  ||f-f_beta||_1 <= 4(n-1)delta + E/(c delta).
Indeed the delta-neighborhood of the 2(n-1) zeros has total length at most 4(n-1)delta, and outside it the weighted defect pays c delta. Optimize delta to obtain ||f-f_beta||_1<=C sqrt(E). If the original upper bounds hold, E<=q0(m0-m0*), so an epsilon excess in mass implies O(sqrt epsilon) physical deviation from the exact periodic satellites.

The square-root relationship with the signed excess E is sharp in general approximate-report models. Pick any secondary interval endpoint and a sufficiently small a>0. Remove saturation from an inside segment of width a and add saturation on its contiguous outside segment of width a. The mass is unchanged, the total L1 distance is 2a, and E is Theta(a²) because Q has a simple root at the switch. Each Fourier coefficient difference is O(j a²), by equal segment lengths and the Lipschitz bound on exp(-ijt). Thus phase errors of order a² can hide physical differences of order a. No uniformly linear stability is possible without exact inequalities.

This constructs a complete marked parametric Pareto family, not a claimed solution to arbitrary unrelated magnitude caps. In the narrow Andrica scaling, m_j* approximately 2(alpha-beta) uniformly across a fixed bank. The exact hierarchy of sine differences gives the genuinely correct finite-angle tariff, while the limit beta=alpha recovers 154's zero-mode bound. The three archive roots are [centered splice with table overlap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/centered-splice-with-ferrers-table-overlap.md), [carry-odds equivariant disclosure](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/carry-odds-entropy-and-equivariant-disclosure.md), and [private wheel holes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-wheel-span-and-private-holes.md). The peer separated-sibling moment detects the same satellite ambiguity through nonlinearity, whereas this theorem measures exact stability in the phase bank.
