# Higher-full tail laws on moving short windows

Fix k and r≥2. On integer starts in [X,X+H) with integers 1≤H≤X, the joint law of the product of the individual r-full parts and the r-full part of the product differs in total variation from its marked profinite law by
```
O_(k,r,ε)(X^ε [ H^(-(r−1)/(r+1)) + X^(1/r)/H ]).
```
One can also retain n mod M, adding (M/H)^((r−1)/r) to the error. These bounds are useful, in particular, in windows of length H≫X^(1/r+δ). They concern typical starts within each window and make no uniform pointwise claim.

Let β=(r−1)/r. Use the [r-full divisor inversion](https://github.com/eliottcassidy2000/math/blob/41e95a9c42fa6118ecd3dacf01cf947466ca79b7/research/erdos-higher-full-block-tail-and-power-range.md). An r-full product D carries O_(k,r,ε)(D^ε) tuples and inversion weight; r-full integers ≤T number O_r(T^(1/r)); their reciprocal tail beyond Z is O_r(Z^(-β)). The local conversion factor is fixed by a bounded modulus. Including n mod M, the error from tuples with D≤Z is O_(k,r,ε)(M Z^(1/r+ε)/H), and the model tail is O_(k,r,ε)(Z^(-β+ε)).

For the empirical tail, a single part above Z can be counted by its r-full divisor ≤O_k(X). Each such divisor costs O(H/d+1) starts, so the total for this case is O(H Z^(-β)+X^(1/r)). This extra endpoint term is what changes in a short window. Otherwise stop the product at its first crossing, giving an r-full D in (Z,Z²]. The tuple costs O_k(H/D+1), since overlapping divisors have gcd dividing the fixed index gaps. Summing gives O_(k,r,ε)(X^ε(H Z^(-β)+Z^(2/r))) starts. Their omitted absolute inversion weight per start is O(X^ε). The tail bounds are unchanged by keeping the actual residue address. Thus choose Z=min(H^(r/(r+1)),H/M) for M≤H and use a trivial bound otherwise. The main-term error is then no larger than O(X^ε Z^(-β)); balancing the other errors proves the claims.

For example if H≥X^θ, θ>1/r, and no additional bank grows, the sharp tail of order Y^(-β)(log Y)^(k−1) transfers uniformly for growing Y≤X^κ whenever κ<min(rθ/(r+1),(rθ−1)/(r−1)). The first restriction comes from counting compatible multishift tuples and the second from single large divisors. This is a moving-window version of the marked CRT argument, distinct from the Pell count for a fixed retained fraction.
