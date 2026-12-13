# The two-tail Artin sieve has the square of the one-tail density

Combine [Hadamard's exact growing two-tail window and wheel](https://github.com/eliottcassidy2000/math/commit/e49e0edd6fa2bc70a44824a95a5b5fc) and [the one-tail Artin product](https://github.com/eliottcassidy2000/math/commit/49faab9c26f78cfa4533dd6753c40cb9775eedf8).

At cap 2^k, consider tails (2+4u,2h+1) with 0<=u<=k-3 and 0<=h<=k-1+u(u+1), the exact window from the two-tail theorem at those u. There are T_k=(k-2)(k^2-k+3)/3 geometric choices. The fraction that is prime-tuple admissible tends to L^2, where L=product_(q odd prime, ord_q(2)=q-1)(1-1/q) is the one-tail limit. This statement allows L=0 and is unconditional. More precisely, put mass k^-3 at each admissible point (u/k,h/k^2). These measures converge weakly to L^2 dx dy on 0<=x<=1, 0<=y<=x^2. If L>0, conditional normalization yields density 3 there.

The two edited offsets measured about the virtual center are U=8u−4 and V=8u+4h−2. For primes q<=k the exact wheel excludes U=0 or V=0 only when 2 is primitive. The map (u,h)->(U,V) mod q has determinant 32, so every finite bank of these primes gives exactly the square of its one-tail product in each fixed rectangle of the scaled domain. This follows by counting equal mesh residue-class lattices with Riemann sums; the bounding parabola has zero area. A possible extra wheel at q=k+1 can veto only if U=0 or V=0.

For any odd q<=k+1, the first vanishing condition removes O(k^3/q+k^2) points: there are at most k/q+1 choices of u, with O(k^2) choices of h apiece. The second removes at most T_k/q+O(k), by counting h at each u. The q=k+1 edge therefore has vanishing mass. If the reciprocal sum over Artin primes diverges, the finite-bank upper bound tends to zero. If it converges, the omitted wheels beyond Y remove at most O(k^3 sum_(q>Y, Artin)1/q+k^2*pi(k+1)), also valid inside any subrectangle. Divide by k^3, let k grow, then let Y grow. The total area is 1/3, which proves the fraction claim and the distribution.

At k=256 an exact wheel count gives 754,410 admissible tails out of 5,527,294. These are candidate patterns, not predicted counts of prime occurrences.

Contrast: U,V are strongly coupled by the upper parabolic bound before rescaling. They split into two independent residue checks for every fixed odd prime, which is why the local factors square without a probabilistic assumption on prime gaps.
