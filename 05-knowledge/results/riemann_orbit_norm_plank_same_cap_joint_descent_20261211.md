# Sharp complex orbit products give a joint descent at exactly d times the cap

The [exact uncapped transport](riemann_uncapped_equivariant_evaluation_exact_pointwise_transport_20261211.md) used large powers of orbit projections. [Shannon's finite-cap coefficient method](https://github.com/eliottcassidy2000/math/commit/fbb46960802b5ddaf0fe329c062f99d3f9a03111) supplies a quantitative descent; [Euler's orbit-product argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797022563746609) removes the lcm in simultaneous descent. Two complex extremal theorems sharpen this route: it fits **the exact cap dM** and its loss tends to one uniformly for the whole capped envelope as M grows. It also allows different weights on the marked points.

Use a degree-d Galois cover with pulled-back mass weight, a unitary equivariant vector m-differential omega, and N marked interior points. Give the marks positive priorities p_i summing to one. Then there is a single descended scalar section sigma of degree exactly dm such that

    (1/d) pullback(eval/mass of sigma)(u_i)
      >= d^(-1/m) p_i^(2/(dm)) · (eval/mass of omega)(u_i)

at every mark. The pullback includes the usual square Jacobian. Zero original evaluations impose no constraint. For equal weights the loss is d^(-1/m) N^(-2/(dm)). This is a complex analytic result, not an integral height estimate.

## A sharp orbit product at one point

In a scalar local frame write F_i for the nonzero vector at target i. The d vectors rho(g)F_i/||F_i|| all have norm one. [Arias-de-Reyna's complex polarization theorem](https://www.sciencedirect.com/science/article/pii/S0024379598101258) gives a norm-one complex linear form ell_i whose product of evaluations on those vectors is at least d^(-d/2) in modulus. Use the degree-d invariant norm polynomial

    P_i(V)=product_g ell_i(rho(g)V).

Then |P_i(V)|<=||V||^d everywhere and |P_i(F_i)|>=d^(-d/2)||F_i||^d. The constant for this single-product construction is sharp when the orbit vectors are orthogonal: their projection magnitudes have squared sum at most one, so AM–GM gives the same upper bound. The regular representation with a basis vector gives a deck-group orbit of that type. This improves on the harmonic-number estimate from spherical log averaging, without making any recurrence assumption on orbit phases.

## Planks combine all marks at the same degree

Scale the list of norm polynomials into the vector Q(V)=(sqrt(p_j) P_j(V))_j. It has norm at most ||V||^d. Use [Ball's complex plank theorem](https://academic.oup.com/blms/article-abstract/33/4/433/333126) on the unit vectors Q(F_i)/||Q(F_i)||, with width parameters sqrt(p_i). It supplies one unit linear functional ell with

    |ell(Q(F_i))| >= sqrt(p_i)||Q(F_i)|| >= p_i |P_i(F_i)|

for all i. Thus the single invariant scalar section ell(Q(omega)) has degree dm and upstairs mass no larger than the original vector mass. Descending divides that mass by d. Taking degree roots gives the claimed simultaneous loss. No lcm of local degrees is involved, and no additional random coefficient loss is needed. If all targets are zero, any nonzero descended witness suffices for the vacuous comparison.

## Exact cap consequence

Given any m<=M, replace omega by its qth tensor power for q=floor(M/m), with tensor product Hermitian norm and representation rho^(tensor q). This keeps every evaluation density and the mass exactly unchanged, since ||omega^(tensor q)||^(2/(qm))=||omega||^(2/m). Its degree m'=qm lies between floor(M/2)+1 and M. Apply the result just proved to that tensor power. Thus one scalar section has degree at most dM, and for any input witness from cap M its joint loss at equal priorities is at most

    exp[(log d+2 log(N)/d)/(floor(M/2)+1)].

For fixed d,N this tends to one uniformly in the original m and target points, without raising the downstairs cap to dM+o(M) or to an lcm multiple. For simultaneous varying priorities the corresponding loss replaces 2 log N by 2 log(1/p_i) at mark i.

The degree multiplier d is unavoidable as a universal *homogeneous invariant scalarization* requirement: for a faithful one-dimensional character of a cyclic group of order d, a nonzero invariant homogeneous polynomial has degree divisible by d. This does not prove that no unrelated downstairs section could reach a given evaluation at a smaller degree.

Replay: 131,328 integer cap pairs checked the tensor-padding interval, through M=512. The sharp orbit-product factor and the weighted simultaneous step use the cited complex polarization and plank theorems.
