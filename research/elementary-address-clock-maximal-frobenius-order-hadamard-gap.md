# Elementary p-addresses have a different maximal Frobenius order

The [cyclic all-prime clock](https://github.com/eliottcassidy2000/math/blob/ec7d2f32b46a53c653f9fce7ca0d077aa3a2a9bb/research/cyclic-clock-canonical-all-prime-frobenius-order.md) is maximally coupled by its group ring. The elementary abelian case shows this cannot be concluded for an arbitrary address group from knowing its one-step Frobenius graph.

For a finite elementary abelian address group V=(Z/p)^d put A=Q_p[V]. Write A=Q_p×∏_(j=1)^L K with K=Q_p(ζ_p) and L=(p^d−1)/(p−1); the blocks correspond to Galois orbits on the nontrivial characters. The endomorphism ψ_p([v])=[pv] collapses every address to zero, so in these coordinates ψ_p(a,x_1,…,x_L)=(a,a,…,a). Let π=ζ_p−1 (for p=2 this is −2).

The unique largest integral order admitting that actual lift is

    M={ (a,x): a∈Z_p, x_j−a ∈ π O_K for every j }.

First, this ring is compatible: for y∈πO_K, (a+y)^p−a^p belongs to pπO_K by the binomial expansion and v_π(p)=p−1. This gives the Frobenius congruence in pM. Conversely, any compatible order O maps by ψ_p to the diagonal Z_p. Subtracting the diagonal gives its transient ideal I=ker ψ_p∩O. For a nonzero projection of I into a K coordinate, choose an element obtaining the least valuation b there. Since x^p∈pI, applying that same projection gives p b≥(p−1)+b, hence b≥1. So O⊆M, with no hypothesis that O contains the group ring.

The normalization index exponent of M is exactly L. For p=2, d=2 the four character values are encoded by the 4×4 Hadamard matrix, whose determinant has magnitude 16. Thus Z_2[(Z/2)^2] has index 16 in Z_2^4, whereas M has index 8: the group ring is strictly smaller even though it itself carries ψ_p. For p=2 and arbitrary d, character orthogonality gives index 2^(d 2^(d−1)) for the group ring, while the maximal compatible order has index 2^(2^d−1). The single collapse on addresses doesn't count how many independent component congruences are really needed.

At primes q≠p the group ring is already finite étale and hence maximal; ψ_q is coefficient Frobenius on that local group ring. Intersecting with the p-adic order M gives the corresponding uniquely largest global all-prime compatible order, with the above local excess supported only at p. This supplies a precise comparison with cyclic clocks, not a claim that finite address groups furnish an absolute shtuka.
