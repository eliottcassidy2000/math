# Critical tower witnesses carry independent Gaussian and arity marks

Combine the [fixed-size Poisson transition](https://github.com/eliottcassidy2000/math/blob/f0b3aa0f67eca875bd1e69bb4b1a24ff749e3138/research/riemann-marked-tower-critical-height-poisson-witnesses.md), the [gamma activity asymptotic](https://github.com/eliottcassidy2000/math/blob/d04836c64c3a0ee62ed0d34d48d7a94d0664c2cf/research/riemann-marked-tower-critical-activity-gamma-product.md), and [Hardy's marginal arity law](https://github.com/eliottcassidy2000/math/blob/612e37c0cd5a03b27414c50260c9d539739a6ede/research/hardy-marked-tower-critical-activity-gamma-product.md). In a critical sequence with geometric expected witness count Λ(n,h)→λ∈(0,∞), mark each surviving h-round witness by its first arity a and by

    Z = [2t a w 2^(h−2) − (h+ρ)] / sqrt(h+ρ),

where w is its source weight, t is the mean-size parameter and ζ(ρ)=2. At exactly n leaves, the marked witness process converges to a Poisson process of intensity λ times the independent product of the arity law proportional to a^(−ρ−1), a≥2, and standard Gaussian law for Z. In particular conditional on the height reaching h, choosing one surviving witness uniformly has these limiting marks. The Gaussian is for the last parked weight, not for the sharply lattice-valued height.

## Marked first moments

In the gamma calculation let y=taw2^(h−2). After the source count is replaced by its Kalmár density, each a contributes a^(−ρ−1), and the remaining common measure is proportional to

    y^(h+ρ−1) exp(−2y) G(y) dy,
    G(y)=∏_(j≥0) [(1−exp(−y/2^j))/(y/2^j)].

The proof there allows a fixed finite restriction on a and an interval restriction on Z: partial summation has the same error, with at most two additional endpoints per interval, and the unrestricted nonnegative upper bound controls the arity tails. On the gamma concentration window |y−(h+ρ)/2|≤h^(2/3), the logarithmic derivative bound on G shows G(y)/G((h+ρ)/2)=1+o(1) uniformly. Outside that window the gamma tails beat the lower bound exp(−O((log h)²)) on the product. Thus the tilted gamma law differs in total variation by o(1) from the gamma law itself. Standardizing that gamma gives the stated Gaussian, independent of the arity mark.

## From first moments to the process at exact size

Take finitely many disjoint mark rectangles, each using arity sets and Gaussian-continuity intervals. In the unmarked factorial-moment proof the total mass of conflicting tuples and tuples outside the size truncation is o(1) for each fixed order. A mark constraint can only decrease those nonnegative contributions. Among the remaining disjoint tuples, the same removal-of-named-types local limit preserves the conditioning ratio uniformly. Their products therefore converge to the products of the marked first moments, giving independent Poisson counts for the rectangles by joint factorial moments. The discarded tails in the first-moment step ensure tightness of the finite process. Upper-height witnesses vanish by the consecutive-mean ratio, so conditioning on H≥h is asymptotically the nonempty-process conditioning.

This law depends on sampling unlabeled nested arity multisets with a single tag. It is not the one-level partition law, and not a result about arbitrary group automorphism loops.
