# The characteristic-three Berggren closure retains genus five through wild ramification

The [tetrahedral specialization at five](https://github.com/eliottcassidy2000/math/blob/f4ea8c70ff2e62d637aa3d130c6ef7267026e09e/research/berggren-cross-ratio-tetrahedral-specialization-at-five.md) gives an A₄ Galois closure of genus zero at five, and S₄ of genus five in characteristic zero. At three the two tame simple branch values disappear as separate points, but the geometric S₄ closure **still has genus five**. Each surviving branch point acquires inertia S₃, with lower filtration S₃,C₃,1.

Work over an algebraically closed field of characteristic three and use λ=−(t−1)^3(t+1)/(4t). The only ramified points are t=1 and infinity. At t=1 the ramification index is three and the derivative in t has a zero of order three: the numerator of λ' is −(t−1)^2(3t²+2t+1), which is a unit times (t−1)^3 in this characteristic. At infinity write u=1/t. The base local parameter 1/λ is −4u³/((1−u)^3(1+u)), whose first two terms are a nonzero multiple of u³−u⁴; its derivative in u again has exact valuation three. Thus each local cubic extension has different exponent 3. The other preimage of each branch value is unramified (t=−1 over zero and t=0 over infinity).

The inertia group of the Galois closure acts faithfully on the four sheets. It fixes the unramified sheet and is transitive on the other three, so is C₃ or S₃. A cyclic cubic wild extension has even different exponent: its ramification groups are either order three or trivial, and their different contributions are multiples of two. Thus the inertia is S₃. Its extension over the chosen cubic germ is tame quadratic, so the tower formula gives Galois different exponent 2·3+1=7. Since the initial contribution from S₃ is five and each subsequent nontrivial group contributes two, the lower filtration is exactly S₃,C₃,1. Over each of the two branch points the global cover has 24/6=4 points. Riemann–Hurwitz gives
```
2g−2 = −2·24 + 2·4·7 = 8, therefore g=5.
```

The orientation quotient is also explicit: the discriminant in characteristic three has square class −λ, so the orientation base is the genus-zero double cover z²=−λ, branched at zero and infinity. Over that base the A₄ cover has inertia C₃ at both branch points and different exponent four at each of their four preimages. Its total curve still has genus five. In particular passing to the oriented sheets at three does **not** produce the genus-zero tetrahedral cover at five.

This distinguishes the two reductions through actual local ramification, not the size of a modulo-two stencil or the list of Fermat primes.
