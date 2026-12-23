# Cycle session 18/223 — 000174: sharp popular-parity geometry and the affine circuit threshold

Start 157, current 174, next 175. [Source overview](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000174-random-3cnf-hard-for-res-parity) prices popular parity questions: a target knows at most d independent answers, so a majority batch has dimension below 2d. We refine that mathematical primitive in two restricted settings. These are exact linear algebra results, not an improvement to the unrestricted random-CNF proof-size exponent.

## 1. Popular isotropic registers
Let U be a finite random subspace of V over F_q, dim U≤d. A vector is α-popular if Pr[v∈U]>α, with 1/2≤α<1. Write P for the span of popular vectors. Independent popular vectors give an immediate bound: if there are k, the expected number contained in U is >kα and at most d. Thus dim P≤ceil(d/α)−1 (for d≥1).

Assume further all U are totally isotropic for an alternating bilinear form B. Any two popular vectors occur jointly with positive probability by the union bound; therefore they are B-orthogonal. Bilinearity gives B|_P=0. If all U are totally singular for a quadratic form Q with polar form B, each popular vector has Q(v)=0, and the same orthogonality also gives Q|_P=0. If w denotes maximal dimension of an isotropic or totally singular subspace in the relevant case (including the radical if present), the exact maximum is

dim P = min(w, ceil(d/α)−1)

as an extremal value over families of U. To attain it, fix that many basis directions in one maximal isotropic/singular subspace and select uniformly all coordinate subspaces of dimension min(d,dim P). Every basis direction then has membership frequency strictly above α by construction, and no vector outside that span occurs.

In a nondegenerate 2w-dimensional symplectic space with d=w this improves the source's generic majority batch bound from 2w−1 to precisely w, a factor tending to two. The strict threshold matters: at *nonstrict* half popularity, choose independently e_i or f_i in each hyperbolic pair. Every resulting U is Lagrangian, each basis direction has probability 1/2, yet their half-popular span is the whole 2w-dimensional space. The same example works in the split quadratic form Q(x,y)=Σ_i x_i y_i. Thus majority compatibility has a sharp jump at one half.

## 2. Sharp affine consistency threshold
Suppose the random target is a consistent system of linear equations a·x=b, with coefficient rank at most d. A named equation is α-popular now when it is *implied* by the system with probability >α. If the conjunction of all popular equations is inconsistent, it contains a minimal inconsistent subfamily C of L equations. Such a circuit has coefficient rank L−1 and any proper subfamily is independent. Indeed a minimal inconsistency has a coefficient dependency with nonzero right side; an additional independent coefficient dependency would allow elimination of some term while retaining nonzero RHS, contradicting minimality.

A consistent target can imply at most min(d,L−1) of the L circuit equations. Taking expectations gives

α < min(d,L−1)/L.

In particular all strictly α-popular equations are consistent whenever α≥d/(d+1). This constant is exact: take the d+1 equations x_i=0 (i=1,…,d) and Σ_i x_i=1. Choose a target uniformly by omitting one equation. Each target is consistent of rank d, each equation has implication frequency d/(d+1), and the full family is inconsistent. More finely, for every circuit length L≥2 and d≥1 the upper frequency min(d,L−1)/L is attained by choosing a uniformly random subset of that size among the L circuit equations. The omitted circuits do not follow from the chosen equations: if the subset has fewer than L−1 rows the missing coefficient is independent, and at L−1 the missing RHS is inconsistent. This works over every field.

For pair equations over F2, take a physical cycle of L distinct edges x_u+x_v=b_uv with odd XOR of rhs labels. Its L equations are a minimal inconsistent circuit. At rank allowance L−1 the exact uniform popularity boundary is 2/3 for a triangle, 4/5 for a pentagon, and 6/7 for a seven-cycle. Individual majority, pairwise compatibility, and common compatibility are genuinely different. Gauss's current circular-arc physical distance cost keeps two named boundary endpoints per read; the present cycle's obstruction likewise appears only after joining every signed edge, not from any single popular boundary question. For a fixed L and rank allowance d, the precise bound becomes min(d,L−1)/L, not a mere majority heuristic.

## Historical links from three older families
- [June Clifford/stabilizer cut-cycle test](https://github.com/eliottcassidy2000/math/commit/ffecbdc7f88ae19111e8cf8f399b0c11022ce207): the archive explicitly warns that tournament CUT and CYCLE are orthogonal MacWilliams duals, NOT generally Lagrangians. The first theorem requires actual isotropy and does not assume that false identification.
- [July balanced lift-Helly gain nerve THM-2658](https://github.com/eliottcassidy2000/math/commit/085c4077064fc977b8fe97a7cc1d3e8b54145aff): pairwise gain data must be joined into one compatible section. The affine circuit result is an exact frequency certificate for the failure of that common section.
- [June S598 Helly entropy ledger HYP-2151](https://github.com/eliottcassidy2000/math/commit/2f670bf0c664c5f9b7bb4a1a386e40f30d4e6545): the minimal full inconsistent circuit length is a literal local-to-global order parameter, and the ratio (L−1)/L quantifies how close every individual check can be to universal while still failing globally.

For a possible Chan–Pak or arithmetic-tensor bridge, one must first show the candidate partial-information spaces are actually isotropic or otherwise constrained. The generic factor-two popular dimension bound still applies when they are arbitrary. No such reduction for the full conjectures is claimed.
