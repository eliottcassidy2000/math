# Exact dyadic bias in the density ladders

The [Dirichlet census](https://github.com/eliottcassidy2000/math/blob/6ee79a4a67179fe60ac8e71c148572f3b8cf3ee4/research/erdos-omission-density-ladder-dirichlet-census.md) counts positive and negative slope–rung incidences by P and B. Their exact 2-adic limiting laws are different even after normalization. Under the uniform incidence measure up to cutoff X, the limits at valuation j are
```
          j=0        j=1        j>=2
P          1/3        1/3        (2/3)·2^(-j)
B          1/6        1/3        2^(-j)
```
In particular the sign and parity marks are not independent. The probability of an even rung is 2/3 on the positive side and 5/6 on the negative side. The asymptotic excess is supported at even rungs: the exact *difference* B−P has limiting valuation distribution equal to the positive law shifted by one.

Proof. For A(n)=2^(ω(n)−1) away from n=1, the summatory function over odd n has leading coefficient one third of the unrestricted one: the local Euler factor at 2 at the leading pole s=1 is (1+1/2)/(1−1/2)=3. This also follows elementarily from the Möbius-divisor convolution restricted to odd integers and the odd divisor hyperbola formula with leading coefficient 1/4. For fixed j≥1, A(2^j m)=2A(m) for odd m>1. Scaling the cutoff to X/2^j gives the positive law. The finite n=1 convention and square correction do not affect limits. By the exact census B(n)=A(n)+2A(n/2), the two branches have equal leading total mass, and their valuation laws are the original and its unit shift. Mixing them gives the table. Likewise the signed difference B−P is the shifted branch apart from the n=1 atom. These are incidence laws for the restricted omission host, not finite-board page counts.
