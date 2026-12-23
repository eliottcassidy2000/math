# Random enlargement, Lah numbers, and the exact tournament path-cover stalk

2026-12-23, rotation 183. A pure combinatorial extension of the archive's THM-848 Walsh needle stalk, prompted by the source overview's distinction between named blocks and cross terms. No algorithmic speedup for clique counting is asserted.

Let S be a fixed k-vertex tournament, k>=1. P_r(S) counts unordered vertex-disjoint directed paths covering its vertices, including singleton paths, with exactly r components. Enlarge S by m new vertices and orient every new edge independently and uniformly, retaining the core S exactly. Let E_m=expected total Hamiltonian paths in the enlarged tournament.

## First exact lift law
2^(m-1) E_m /m! = sum_{r=1}^k (m+1)_r P_r(S)/2^r,
where (x)_r is falling factorial and an infeasible r>m+1 contributes zero.

A global Hamiltonian permutation has r maximal runs in the fixed core, each a directed path. Fix their unordered path cover, order the new vertices in m! ways, choose r out of m+1 slots and order the runs, yielding (m+1)_r arrangements. Exactly k-r consecutive edges lie in the core; all remaining m+r-1 required edges are independent fair orientations. This proves the law, valid even at m=0.

## Second lift law and exact coordinate transformation
For j>=1 let A_j(S)=sum_F 2^c(F) omega_S(F), over even-component linear forests with 2j edges, using THM-848 notation. Set A_0=1 and D=floor((k-1)/2). For n=k+m and mu_n=n!/2^(n-1),
E_m/mu_n = sum_{j=0}^D A_j(S)/(n)_(2j).
Indeed the archive's exact Walsh forest expansion at size n survives averaging precisely for forests contained in the unchanged core. The surviving weights are literally the same physical marks; only the factorial scalar changes.

Multiplying by the normalization of the first law gives the polynomial identity
sum_r (m+1)_r P_r/2^r = 2^(-k) sum_j A_j (m+1)^(overline{k-2j}),
with rising factorial on the right. Consequently the exact triangular dictionary is
P_r = 2^(r-k) sum_{j=0}^D A_j L(k-2j,r),
L(d,r)= d!/r! * binom(d-1,r-1) (zero if r>d).
These are the unsigned Lah numbers. The identity follows by expanding
x^(overline d)=d! binom(x+d-1,d)=sum_r d! binom(d-1,r-1) (x)_r/r!.
Thus all path-cover counts lie in the same D+1-dimensional linear span as the even needle stalk. The scalar P_{k-1} is forced; odd gaps in r do not create extra independent coordinates. The triangular pivot rows r=k,k-2,... (including known A_0) reconstruct the A_j, with coefficient L(r,r)=1. For k=5 the two free coordinates are A_1 and A_2; P_1=H, and P_3 receives A_1 but not A_2. This gives a direct graph-combinatorial setting for the prior one-step drift invariant.

## Sharp lift read budget
D consecutive enlargement expectations, m=0,...,D-1, recover the entire nonconstant stalk, with no need for k separate slot evaluations. For D=0 nothing needs reading. For D>=1 subtract the constant from the normalized lift law. The D by D coefficient matrix is M_ij=1/(k+i)_(2j), i=0,...,D-1 and j=1,...,D. Its determinant is nonzero.

Proof by beta integrals:
M_ij = integral_0^1 t^(k+i-2j)(1-t)^(2j-1) dt/(2j-1)!.
Factor a common positive measure dnu=t^(k-2)(1-t)dt and the positive column constants. The remaining matrix is integral t^i z(t)^(j-1) dnu, where z(t)=((1-t)/t)^2 strictly decreases. By expanding the determinant and symmetrizing the integration variables its determinant equals 1/D! times the integral of det[t_l^i] det[z(t_l)^(j-1)] over product measure. On ordered t_l the two Vandermondes have opposite ordering, so the product has constant sign (-1)^(D(D-1)/2), nonzero off collisions. Finite integrals follow from k-2D>=1. Thus the determinant has exactly that sign. The same argument works for any consecutive starting m>=0.

Minimality is linear-algebraic: on the tournament arc cube, the A_j are nonzero functions in pairwise disjoint homogeneous Walsh degrees, so together with the constant they are independent. Fewer than D scalar linear probes cannot recover that linear stalk. This does not exclude nonlinear recovery on the finite set of realized vectors, nor claim a single enormous encoded integer cannot distinguish finite states.

## Verification
For every labeled core at orders 2 through 5 and m=0,1,2, computed path-cover counts by all core permutations and cut positions, dividing by r!, then compared the first formula with full enlarged permutations counting the compatible core adjacencies and weighting by 2^(number of fixed core adjacencies). All 3,294 comparisons exact.

## Roots
- THM-848: https://github.com/eliottcassidy2000/math/blob/664dd084ddd4608a97b909cdd06eea990c353c95/01-canon/theorems/THM-848-hamiltonian-path-walsh-needle-stalk.md — exact Walsh forest expansion and existing fixed-size random-flip Krylov reconstruction. The new operation is size enlargement, and the read matrix is reciprocal falling factorial rather than powers of flip eigenvalues.
- THM-4761: https://github.com/eliottcassidy2000/math/blob/664dd084ddd4608a97b909cdd06eea990c353c95/01-canon/theorems/THM-4761-random-tournaments-the-forest-identity-is-the-walsh-chaos-decomposition-of-kappa.md — separate forest chaos.
- Archive session248 recursive vertex-support spectrum: https://github.com/eliottcassidy2000/math/blob/664dd084ddd4608a97b909cdd06eea990c353c95/05-knowledge/results/session248_recursive_symmetry_20261110/bridges/PROOF.md — core remains on the same named vertices.
- Shannon's new all-interval Mac Lane bracket count: https://github.com/eliottcassidy2000/math/commit/3661f8e48dbf4e537632ae9e2b771c9cc25d57b3 — paths in the present result are unordered maximal runs, not arbitrary brackets; Lah coefficients price their arrangements exactly.
- Exact colex Ferrers ruler: https://github.com/eliottcassidy2000/math/commit/26f4be29c1273dd289c69317a2e41b9b26dc45bc — rising/falling factorial conversion retains the original core while size varies.

This gives a proven information-compression identity for tournament path covers and random enlargement, not a proof that all Chan–Pak targets are realizable.
