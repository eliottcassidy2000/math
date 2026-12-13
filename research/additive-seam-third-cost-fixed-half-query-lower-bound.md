# A fixed half-cost bank must read almost everything at the third seam level

In the binary third-cost class (q=2^d>=65,536), an unknown mask is determined by its fiber subspace K, its edited row x, and a nonzero edit covector beta in the three-dimensional annihilator W=K^perp. A raw query asks for the number of bad pairs in one named affine hyperplane, returning a single exact scalar. The [full half-spectrum decoder](https://github.com/eliottcassidy2000/math/blob/f3fad12bd2b4b181039fc65989a5f9c50c98f536/research/additive-seam-third-cost-half-decoder-and-bandwidth.md) reconstructs the mask. Here its sharp fixed-bank complexity is **2(q−2)** raw queries, out of 2(q−1) available half costs. Even allowing adaptivity, if only beta is unknown and W,x are given, the exact worst-case is **six** raw half queries, versus three direct edge queries.

## The singleton signal

For each nonzero normal lambda, there are two affine halves with equations lambda(y)=0 or 1. The two costs depend on W through whether lambda belongs to W. For fixed W and x, dependence on beta is simpler: exactly one scalar coordinate, the half containing x with normal lambda=beta, is reduced by q/4 relative to the generic shifted value for normals in W. The half not containing x carries no information about beta. All other normals are insensitive to beta.

With W,x given, a raw half query can therefore only test one candidate beta for equality (or give no information). There are seven candidates. A worst-case transcript can reply “not this one” six times, and testing six candidate normals suffices. Direct edge reads at x along a quotient basis give three linear bits and recover beta, with fewer than three binary queries impossible by counting.

## Fixed bank when the mask is unknown

Suppose a bank fails to read both sides at two distinct normals lambda,mu. Extend those normals to a 3-space W (they are independent over F₂). For each normal choose a side not in the bank. Since the normals are independent, there is an edited row x in both unqueried sides. The two legal masks with the same W,x but with beta=lambda and beta=mu now differ only on the two missing scalar coordinates. Therefore it is necessary to query both sides at all but at most one normal. This is true even for a randomized fixed bank required to give an exact result without error for every mask: by finiteness all masks must be handled correctly on a common probability-one set of draws.

Sufficiency: omit both sides of one designated normal nu and read every other normal in full. The elevated baselines reveal all but at most one of the seven nonzero points of W, so their span gives W. If an elevated opposite pair is equal, it reveals beta; otherwise beta=nu. All other observed normals have unequal costs, with the more expensive side containing x. Those normals span the dual space (at least q−3 nonzero normals remain), so x is unique. This gives the sharp upper bound.

This result concerns exact scalar half-cost reads. It does not apply to aggregate linear combinations of half costs, or to the different one-bit optimal-flat model. In particular, the almost-complete fixed bank is not a lower bound on the full adaptive problem with W and x unknown.
