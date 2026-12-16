# One Witt product: étale width versus a square-zero phase

Use the [global phase-bank setup](https://github.com/eliottcassidy2000/math/blob/3740ec6ca6e1b32cb11f2d38c2c8d40ab4f1e35a/research/rh-witt-global-phase-bank-beats-routing-obstruction.md). Over R=Z/N, P_z(T)=∏(1+z a_j T^j) truncated at D, L(T)=Σ a_j T^j, and d is the maximum surviving interaction order over all prime components. The cited result minimizes the number of scalar-weighted phase products over a common free extension. Here the decoder can instead apply any fixed **R-linear map on the underlying coordinates**. Count the total ranks of the algebras in which products are evaluated, not simply the number of displayed products. A degree-d multiplication state and a scalar multiplication state have different costs.

## Étale phases: sharp total width d, and one wide product suffices

For each read i allow a finite étale R-algebra A_i of rank f_i and one phase z_i∈A_i. Suppose an R-linear map on their direct sum recovers L, coefficientwise and with the same map at every T degree, for every allowed tap bank in this model. Then Σ f_i≥d. The optimum is attained by **one** product in a degree-d étale extension.

Upper bound: at each prime choose a monic irreducible polynomial of degree d with a nonzero root over its residue field, and glue the polynomials by CRT over R. With η its root, multiplication by η is invertible and the powers η,η²,...,η^d form an R-basis because 1,η,...,η^(d−1) do. In P_η−1, the η-coordinate in this shifted basis is L. No choice of d different evaluation points is needed if one can pay for the full rank-d state.

Lower bound: at a prime whose surviving interaction order is d, Boolean face subtraction of an r-element subset of a surviving family forces the mod-p decoder to take the tuple (z_i^r)_i to the Kronecker value [r=1], for r=1,...,d. Indeed the isolated monomial has coefficient of valuation <k; its cancellation gives the asserted congruence mod p. For each finite field factor of each A_i mod p in which z_i is nonzero, take the minimal polynomial of that z_i over F_p. The product Q(X) of these polynomials has nonzero constant and degree at most Σ f_i. The tuple of evaluations of XQ(X) vanishes, including in factors with zero phase. If Σ f_i<d, linearity of the decoder and the forced moments say that the evaluation of XQ(X) has output Q(0)≠0, a contradiction. This holds even when the linear map on base coordinates cannot be represented by scalar weights in a common extension.

## Changing the algebra removes the dependence on d

Allow the free rank-two algebra R[ε]/(ε²), whose residue algebras are not reduced. One evaluation at ε gives
```
∏ (1+ε a_j T^j) = 1+ε L(T).
```
The ε-coordinate returns L. At d≥2 a single rank-one state cannot do it: at a prime admitting a surviving pair, the moments force u z=1 and u z²=0 mod p, impossible. Thus the exact total-width minimum is 2 in this enlarged model (1 when d=1 and 0 when d=0). Higher truncated jets give the first s interaction orders in one rank-(s+1) product. Simply projecting a nilpotent phase to a residue *field* loses the useful direction; that is the step where the étale lower bound ceases to apply.

There is no contradiction with the previous scalar-weighted lower bound: ε is not invertible, and the map sending ε to 1 is linear over the base, not over the phase algebra. Nor do dual numbers preserve independent physical edits on ordinary rails. This describes what the *tangent* or first-order product observer keeps, not a bounded-size unweighted tournament or RH estimate.

Archive cross-checks: the [phase bank and the common rail pentagon](https://github.com/eliottcassidy2000/math/blob/3740ec6ca6e1b32cb11f2d38c2c8d40ab4f1e35a/research/rh-witt-global-phase-bank-beats-routing-obstruction.md), the [four-offset distinction between numerical reduction and a lifted named symmetry](https://github.com/eliottcassidy2000/math/blob/5960c5b527990d448b2486a01ac6039f898b4438/research/beal-four-offsets-aliquot-and-cm-quarter-turn.md), and the [marked lattice observer](https://github.com/eliottcassidy2000/abstract-structures/blob/5d74b46315ee10a747081f1fa6faf00f88403e62/concepts/marked-reads/magic-square-diagonals-anchored-triangle-torsion.md).
