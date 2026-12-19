# A variable-ratio Fermat bound from a signed linear descent

Let D E=2^M+1 with 1<D≤E, r=v₂(D−1)=v₂(E−1)>0, and d=M−4r>0. Write B=2^r, ρ=2^d, D=1+aB, E=1+bB. Then the following bound is unconditional and uniform in d,r:
    log₂(E/D) < d + 2d(1+√(1+2r/d)).
In particular any bounded-distance family just below the quarter-depth cutoff has E/D ≤ exp(O(√r)), although the [bounded-ratio exclusion](https://github.com/eliottcassidy2000/math/blob/7630bd645523b71b63bde6b8a162fd8be7f318f1/research/heraclitus-fermat-quarter-depth-balanced-pairs-effective-exclusion.md) forces its factor ratio to escape every fixed bound. This is a restriction on potentially existing factor pairs, not an existence statement or a Fermat-prime cutoff.

## Carry and the first signed crossing

The [older deep-factor proof](https://github.com/eliottcassidy2000/math/blob/b56b5a8a0add091cf353358417e0fb866a670692/research/heraclitus_fermat_deep_2adic_factors_classical_cutoff_20261215.md) covers 4r≥M. For d>0, the same expansion gives a+b=qB with q a positive odd integer and ab+q=ρB². Thus a²−qaB+ρB²=q.

If a≥B then ab<ρB² gives E/D≤b/a<ρ. Assume a<B and start x₀=B,x₁=a, x_(j+1)=q x_j−ρ x_(j−1). For j≥1 the x_j are odd, so there are no zero terms before the first negative term. The invariant
    x_j²−q x_j x_(j−1)+ρ x_(j−1)²=qρ^(j−1)
follows by multiplying the previous form by ρ under one recurrence step. It gives
    x_j³=ρ^(j−1)x_(j+1)+x_(j−1)(ρ^j+x_j x_(j+1)).
While x_(j−1),x_j,x_(j+1)>0 this implies x_(j+1)/x_j < x_j/x_(j−1). Hence the positive terms are bounded by B(a/B)^j, and some first negative term must occur. Let x_j=x>0 and x_(j+1)=−s<0 at that crossing. Then j log₂(B/a)≤r, and the next invariant yields the exact terminal constraint
    q(ρ^j−xs)=s²+ρx².
In particular xs<ρ^j and x,s<ρ^j; both are positive integers. Therefore q+1<ρ^(2j+2). The first backward step is x_(j−1)=(qx+s)/ρ<ρ^(3j+1). Each remaining backward step through positive terms grows by less than q/ρ<ρ^(2j+1). Consequently
    B<ρ^(3j+1+(j−1)(2j+1))=ρ^(2j(j+1)).
This gives j>(√(1+2r/d)−1)/2. Combining the upper and lower bounds on j yields log₂(B/a)<d(1+√(1+2r/d)). Finally E/D≤b/a<ρ(B/a)² gives the displayed result.

The argument retains the variable trace q through its signed terminal record rather than replacing it with a bounded coefficient. The identities and strict inequalities were replayed for all 45 qualifying factorizations of 2^M+1 with 5≤M≤36 and a<B,d>0, using trial division followed by the exact integer recurrence. No claim is made that these finite examples exhaust Fermat factor types.
