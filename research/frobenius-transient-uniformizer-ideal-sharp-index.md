# Sharp index surcharge for stable Frobenius with a fiber-fixed product frame

The [eventual unramified core theorem](https://github.com/eliottcassidy2000/math/blob/484c0821f9812debc27d97ccc8ef71ecba0c5e04/research/frobenius-lift-eventual-unramified-core-ramified-staircase.md) shows that the stable rational image is unramified and maximal. For a broader obstruction on the full order, consider a finite étale Q_p-algebra A with maximal order M and a finite-index unital Z_p-order O stable under a Frobenius lift φ. Suppose a nonempty subset of factors of A is permuted invertibly by φ, with projection to that union satisfying commutation with this permutation/automorphism. Then the projected O is itself an order admitting an invertible Frobenius lift: on its projection the relation descends modulo p by projecting the original congruence. Hence the projected O is maximal and all those factors are unramified. In particular, an obstruction on an isolated recurrent factor cannot be hidden by gluing its integral coordinates to transient factors.

For the specific rank-one-base rational shift of the source, replace p-adic conductor depths by uniformizer depths, allowing fractional p-adic guard sizes. Assume the order decomposes additively as the diagonal Z_p plus the disjoint coordinate ideals I_j⊂O_K. Then separation is valid and the exact conditions are
```
I_j^p ⊆ p I_j  and  I_j ⊆ p I_(j+1) for j<r.
```
For ideals I_j=π^a_j O_K, the first means (p−1)a_j≥e, where e is the ramification degree (ordinal p, not the uniformizer π). The second means a_j≥a_(j+1)+e. Scalar diagonal values already satisfy Fermat's little theorem. Necessity uses one isolated coordinate; sufficiency follows by expanding (a+u)^p−a^p, since all intermediate binomial coefficients are divisible by p. It follows that the cheapest such order has exponents
```
a_j = ceil(e/(p−1)) + (r−j)e.
```
The Z_p-index exponent is f[r ceil(e/(p−1)) + e r(r−1)/2], where f is the residue degree. The source's integer p-conductor staircase rounds the floor up to e, and is sharp in that subfamily, but it need not be optimal among uniformizer-ideal frames.

Example: in the golden ramified quadratic frame at p=5, e=2,f=1. The least uniformizer depths are (2r−1,2r−3,…,1) and the index exponent is r² rather than r(r+1). The one-digit per step loss in p-adic units remains; only the final integral guard can be thinner. This still concerns transient lifts and does not make the golden factor recurrent or construct an absolute shtuka.
