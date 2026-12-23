# Coalescing ports yield a continuous interpolation of odd-jet orders (167)

Manifest only: 000167-choiceless-cannot-solve-equations, tree b023daae4587ddf882f44ac02b9e31688b72b815. Independent spectral math. [166](https://github.com/eliottcassidy2000/math/commit/fa047a20b75ddcc9d6ffda31b9810ff7657a2ff1) gave r separated ports, while 164 gave one port. Here continuously merge r short arc additions near one original endpoint, keeping their distinct geometric addresses.

Fix an original cyclic eigenvalue with multiplicity m, and an endpoint t0 where its folded eigenpolynomial is nonzero. Insert r disjoint arcs of lengths comparable to eps at t_i=t0+c_i eps^gamma, with distinct fixed positive c_i, 0<gamma<1. They lie in the unoccupied gap near t0 for small eps. Thus internal interval width eps, inter-port spacing of order eps^gamma, and all ports coalesce in the limit. Let Delta_l be ordered eigenvalue shifts at the original multiplet, l=0,...,m-1. Then
   Delta_l=Theta(eps^[gamma(2l+1)+(1-gamma)(2floor(l/r)+1)]).
At gamma=0 (fixed distinct ports within a sufficiently small neighborhood) this is 166; at gamma=1 or faster coalescence the appropriate union of arcs has diameter and measure comparable to eps and all orders revert to 2l+1. Thus discrete multiplicity and continuous merger are bridged by a precise fractional valuation.

## Determinant proof that retains all physical locations
In the compressed residue basis, f(t) is a nonvanishing smooth scalar times successive exponentials. For the positive compressed perturbation G, every k-by-k principal Gram minor has an integral representation
  det G_J = (1/k!) int ... int |det[f_j(t_i)]_(j in J, i=1..k)|² prod dt_i
over the union of inserted arcs. This is the finite Cauchy-Binet/Andreief identity. Factor the common scalar; for the FIRST k consecutive powers the determinant is a unit phase times the exact Vandermonde prod_(i<j)(e^(it_i)-e^(it_j)). For any selected k powers it is that same Vandermonde times a Schur polynomial with uniformly bounded coefficients and modulus on the compact unit circle. Hence the FIRST principal minor supplies a lower bound for the sum E_k of all principal minors, and all others are bounded above by a constant times the same integral.

Condition on the occupancy a_i of the r arcs by the k integration variables. For pairs in one arc, chord differences scale as eps; across arcs they scale as eps^gamma. After changing each local variable to its fixed-length scale, within-arc Vandermonde integrals have strictly positive constants, while all inter-arc factors are uniformly bounded above and below by constants times eps^gamma. Thus that occupancy contributes exactly in order
 eps^[k+2 sum_i C(a_i,2)+2gamma sum_(i<j) a_i a_j]
 = eps^[gamma k²+(1-gamma) sum_i a_i²].
The finite sum is dominated by the smallest exponent, minimizing sum squares over nonnegative integer occupancies with sum k. Its minimum is S_r(k)=r q²+u(2q+1), k=rq+u, 0<=u<r. Therefore
    E_k=Theta(eps^[gamma k²+(1-gamma) S_r(k)]).
Since E_k is the elementary symmetric polynomial in nonnegative eigenvalues, it is within a combinatorial constant of the product of the largest k eigenvalues. Ratios of consecutive k imply the claimed order of each, because S_r(k+1)-S_r(k)=2floor(k/r)+1. The PSD-relative Schur estimate of 164 carries these orders from the compressed Gram to the full eigencluster, uniformly as all inserted arcs coalesce.

For gamma>=1 the union lies in an O(eps) interval and contains a subinterval of length comparable to eps. The same Vandermonde upper and lower estimates give E_k=Theta(eps^(k²)). Overlapping arcs should be taken as a union, not counted twice; the argument remains valid.

## Two explicit structural consequences
For two ports, the first four exponent orders are 1, 1+2gamma, 3+2gamma, 3+4gamma. At gamma=1/2 these are 1,2,4,5: even orders emerge from two odd local ladders because inter-port geometry contributes its own valuation. For three ports and gamma=1/2, the first six are 1,2,3,5,6,7. Thus the user’s odd/even interpretation can be studied via a continuous degeneration, not merely a static binary category. More generally the determinant exponent of the whole multiplet is gamma m²+(1-gamma)S_r(m), a straight interpolation between the square and the balanced square sum.

Roots: [entering-line renewal memory](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/entering-line-renewal-memory-incidence-diagonal-removal.md), [entropy-threshold phase lock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/entropy-threshold-lattice-phase-lock.md), [centered table splice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/centered-splice-with-ferrers-table-overlap.md). Peer named Smith gluing keeps distinct high-valuation ports even when their visible residues coincide; here a confluent Vandermonde exposes exactly how long the distinction remains resolvable. Restricted spectral theorem, not a proof of the target conjectures.
