# Selecting even long legs is a reciprocal factor-budget problem

Use [Lagrange's exact binary carrier price](https://github.com/eliottcassidy2000/math/blob/00b4b6893a5e04087338ab704d98f433d0f60ff1/research/lagrange-odd-clock-multiple-long-distance-commutator-price.md), but allow the nonempty set of even commutation-failure distances to be chosen. For odd ℓ=2k+1, take only even long distances 2s>k. Put J=floor(k/2)+1 and W=ℓ−2J, and assume W≥1 (otherwise there is no allowed even distance).

Factor X^ℓ−1 over F₂. Apart from X+1, group factors into reciprocal orbits: one self-reciprocal factor or the product of a reciprocal pair. Let their degrees be w₁,…,w_t. Then the optimum among all allowed even-distance subsets is

    m = 1 + max { ∑_{i∈S} wᵢ : ∑_{i∈S} wᵢ ≤ W−1 },
    minimum auxiliary order = 2^[2(ℓ−m)+1].

This is a subset sum in degrees, not a search over sets of physical distances. It is not an estimate for the whole short-model group.

## Why the factor budget is exact

On either of the two shores, the binary commutator read is f(X)=Σ(X^s+X^(ℓ−s)) on the support [J,ℓ−J]. Every nonzero choice has a first exponent a and last exponent ℓ−a, so f/X^a is monic, reciprocal, and of odd degree at most W. The gcd with X^ℓ−1 is reciprocal, since both polynomials are reciprocal and have nonzero constant terms. It contains X+1 because f(1)=0. The modulus is squarefree (ℓ is odd), so each other reciprocal orbit must be kept whole. This proves the upper bound on the gcd degree m.

Conversely, choose a reciprocal divisor g of the displayed maximum degree m and put f=X^((ℓ−m)/2)g. Its support lies inside [J,ℓ−J], and its reflection about ℓ/2 makes it exactly a legal symmetric selection of even distances, with no unpaired middle term. The gcd is g itself. Lagrange's rotating construction realizes the corresponding rank price, proving the optimum.

For ℓ=15 one has W=7. The order-three block has degree 2 and the order-five block degree 4, exactly filling the budget W−1. Hence 2^17 is the optimum over *all* even long legs, not just the listed three. More generally, if ℓ is an odd prime at which 2 has order ℓ−1 modulo ℓ, all nontrivial factors form one block too large to fit. Every nonempty choice of even long distances then has exactly the same auxiliary order 2^(2ℓ−1); there is no rank saving to be had by adding legs.

This gives a simple explanation for when adding several long legs can or cannot save rank: only entire reciprocal orbits of the odd-cycle frequency space can be removed, and the length of a physical seam bounds their total degree.
