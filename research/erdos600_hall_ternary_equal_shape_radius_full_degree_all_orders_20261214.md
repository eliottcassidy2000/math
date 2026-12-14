# Equal-shape ternary Hall gauge repair attains full degree in every order

**Theorem.** For each n≥3 there is a positive-integer, exactly-three-parent exit profile on n parents with unit physical column budgets and prescribed shape (1,1,1) at every row whose least physical gauge-repair error has algebraic degree exactly n. The maximum is therefore n already at arity three, contrasting with the [sharp n−1 bound for every ordinary two-parent graph](https://github.com/eliottcassidy2000/math/blob/8dd94aab87756e0ac8dd08984b32750098c910e4/research/erdos600_hall_two_parent_gauge_degree_uncrossing_20261214.md). The [cubic ternary example](https://github.com/eliottcassidy2000/math/blob/85b788fa619f5201b4305b063dc6f920bafed16f/research/erdos600_hall_equal_shape_three_parent_cubic_radius_20261214.md) is an independent base case; the new step is every order without changing any prescribed shape.

## Transfer: a marked circulant eigenvalue becomes a physical certificate

For a positive gauge x=(x_i), a common row coefficient s_e gives column i total gauged error Σ_e |c_ei x_i−s_e|, to be divided by x_i. In each row order the three gauged input coefficients as low, middle, high. Choosing the middle value as s_e makes the low and high endpoints pay the corresponding gaps and the middle pay zero. On a fixed strict-order chamber, write Bx for this vector of gauged column errors; it is linear.

Suppose in this chamber Bx=t x for x>0, and ℓ^T B=tℓ^T for ℓ>0 whose three weights in every row satisfy the strict triangle inequalities. Then the actual optimum is t. The middle proxy gives an upper bound. For the lower bound at an arbitrary positive gauge u and arbitrary coefficients s, price the errors by ℓ. In each row, for i,j in that triple put a_ij=(ℓ_i+ℓ_j−ℓ_k)/2, with k the remaining endpoint. These are nonnegative. The triangle inequality, summed with prices a_ij, bounds the priced row error below by Σ_{i<j} a_ij |c_ei u_i−c_ej u_j|. At the middle proxy these inequalities are equalities. For all u, the latter convex function is bounded below by its linear extension from the strict-order chamber of x, since each weighted absolute value is bounded below by the chosen signed linear form. Summing gives a universal lower bound ℓ^T B u=tℓ^T u. Any trial error t' would bound the same priced error above by t'ℓ^T u, proving t'≥t. No other chamber has to be guessed or ignored.

## A circulant chamber with an observable eigenvalue at every order

Use parents in Z/n; write S u at i for u_(i+1). For each i form a row with physical coefficients (1,3,5) at (i,i+1,i+2), in the displayed order. Near u=1 this is the low-to-high order, and the median removes the middle error. Summing the high and low contributions to each column gives
```
B_0 = 4 I + 3(S−S^(-1)).
```
For odd n this matrix already has simple spectrum: for distinct nth roots z,w, equality z−z^(-1)=w−w^(-1) would imply w=−z^(-1), impossible for odd n.

For all n≥4 we may additionally use a second family with physical coefficients q(1,3,5) at (i,i+1,i+3), q>0 rational. The matrix then is
```
B_0 = (4+4q) I + 3(S−S^(-1)) + 3q(S−S^(-2)).
```
The added term separates every collision of the first. For unequal roots z,w with w=−z^(-1), equality of z−z^(-2) and w−w^(-2) implies z+z^(-1)+z²−z^(-2)=0. The first pair of terms is real, the second pair imaginary. Hence z+z^(-1)=0, which gives w=z, a contradiction. Thus only finitely many q are excluded, and any other positive rational q gives simple spectrum. Neither family introduces a repeated parent in a row. For n=3 just use the first family.

Because B_0 is circulant, its left and right eigenvectors for its real constant-vector eigenvalue are both 1. Changing just one high coefficient in the first family by a small positive rational d changes B_0 to B_0+d E_00 (use the row whose high parent is 0). The simple eigenvalue at the constant vector has a real branch t(d) with continuous real left and right eigenvectors tending to 1. For sufficiently small d both remain positive; all median orders and all strict triangle inequalities needed in the certificate persist. Consequently t(d) is exactly the global radius, not just one local eigenvalue. This uses the named Fourier coordinates of the circulant: their support at the single edited coordinate is essential, just as in the [atlas's marked-read register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-register-cross-topic-index.md). No absolute descent or tournament reconstruction is implied.

## The marked characteristic pencil is irreducible

Put P(X)=det(XI−B_0). Every diagonal cofactor of XI−B_0 is identical by cyclic symmetry, so the cofactor of entry 00 is P'(X)/n, by the derivative-of-determinant identity. It follows that the perturbed characteristic polynomial is
```
                  P(X) − d P'(X)/n .
```
P has simple roots, so P and P' are coprime. The polynomial is linear in d and primitive over Q[X]; hence it is irreducible over Q(d) as a polynomial in X (it is monic in X). Substitute d=1/K: irreducibility over Q(K) persists. The integer-specialization form of Hilbert irreducibility, for instance [Serre, Topics in Galois Theory, §3.4](https://www.math.mcgill.ca/~darmon/pub/Articles/Serre/c.pdf#page=40), gives arbitrarily large positive integers K for which this degree-n polynomial remains irreducible over Q. Take K large enough for the two eigenvectors and the chamber certificate above. Finally multiply all physical coefficients by a common positive integer to clear denominators; the optimum scales by that same integer and retains its algebraic degree. This proves the existence of integer profiles in all orders; the argument does not supply a uniform small bound for the required integer coefficients.

For the ambient degree upper bound, the [multivalent LP theorem](https://github.com/eliottcassidy2000/math/blob/5c2a013136916e141f454765326db623a24ae224/research/ramanujan_hall_gauge_algebraic_degree_multivalent_proxy_20261214.md) places the trial parameter in only n budget rows. The distinct [weighted-shape cycle](https://github.com/eliottcassidy2000/math/blob/b932ecdf3bbbbe10e28bcd3c80e260fa638214da/research/ramanujan_hall_weighted_cycle_sharp_parent_degree_20261214.md) also reaches degree n, but by changing the prescribed row shape, which this construction never does. None of these are exact fixed-matrix leakage hardness results or all-order extremal bounds for Erdős #600.
