# Truth-table rigidity suggests a sharp regularity test for Collatz tower encodings

[Kjos-Hanssen's TT rigidity project](https://github.com/bjoernkjoshanssen/tt-auto/blob/main/TT_RIGIDITY.md) uses independent masks and a generic row comparison to obtain a Borel representative before concluding rigidity of the truth-table degree order. The transferable question here is what regularity an exact Collatz-to-tower encoder can have. The result below is about that encoder, not about arbitrary automorphism towers. It uses no theorem about automorphisms of the truth-table degrees.

Let T take n to n/2 when n is even and (3n+1)/2 when n is odd. Let F be any function of a discrete state set, and suppose the encoder g satisfies g(Tn)=F(g(n)) wherever the indicated domain is defined. For an abstract group encoder, F([G])=[Aut(G)].

## 1. On positive integers, continuity anywhere already kills every prime-to-three distinction

Suppose g is defined on the positive integers and is continuous at just one point in the inherited 2-adic topology. Then there is a single F-fixed value shared by g(y) for **every** positive y prime to three. In particular if g is continuous everywhere on the positive integers then it is constant. No 2-adic extension is assumed.

Indeed, some congruence cylinder of positive integers has constant label c. Refine it to fix a parity word of length m ending in an odd step. This is possible because within any word of length m−1, adding 2^(m−1) flips the next parity: T^(m−1) changes by the odd factor 3^j. On the refined cylinder the exact image of T^m is a tail of an arithmetic progression a mod 3^o, where o≥1 is the number of odd steps, and a≡2 mod 3 since the last step is odd. To see the tail statement, increment an input by 2^m: its parity word is unchanged and the output increases by 3^o.

For any y prime to three, choose arbitrarily large k so that 2^k y≡a mod 3^o. This uses the primitive root 2 modulo 3^o, which follows from its order two modulo 3 and v₃(2^(2·3^j)−1)=j+1. Then 2^k y is in the image progression. Starting in the cylinder and applying m+k steps gives g(y)=F^(m+k)(c). Taking y=1 shows that the forward orbit of c eventually lies on a cycle of period dividing two, because T(1)=2 and T(2)=1. For arbitrarily large k, the parity of k is determined solely by y mod 3. If that cycle had period two, g(5) and g(8) would be equal (both inputs are 2 mod 3) and interchanged by F (T(5)=8). That is impossible. Thus the cycle is a fixed point. Finally the prime-to-three integers are dense in every positive 2-adic cylinder, so an everywhere continuous map cannot take any other value on multiples of three.

This goes beyond the obstruction to polynomial-order group encodings: the target labels can be arbitrary finite group isomorphism types, and the map need not be arithmetically defined.

## 2. On Z₂, a point of continuity alone forces complete collapse

The [Bernstein–Lagarias parity conjugacy](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/3x-1-conjugacy-map/6975BB4A8C46CF6842217043AAF9EC13) identifies T with the single-sided full binary shift σ. If g is continuous at one point, some prefix cylinder has one value c. The shift by its prefix length maps that cylinder onto the entire space, so exact equivariance makes g globally constant. In particular a Baire-class-one exact discrete encoder must be constant, by the continuity theorem for pointwise limits of continuous functions on a Polish space.

A weaker generic conclusion needs only Baire measurability and a countable target. Even if equivariance holds only on a comeager set, there is a unique F-fixed value on a comeager set. To prove this, take a fiber of a label a that is comeager in a nonempty cylinder U. The exceptional set of equivariance and its iterated σ-preimages are meager since σ is open and continuous. For every sufficiently large n, σ^n maps U homeomorphically onto the space after fixing any length-n prefix that extends U. Evaluating on preimages in that prefix cylinder shows that g=F^n(a) on a comeager set of the whole space. Two consecutive such n force a common value and F fixes it. This step mirrors the TT proof's use of an open rectangle and generic comparison, but here it is a direct shift calculation.

The distinction between exact and generic is real. Let E be the countable dense set of 2-adic inputs eventually hitting {1,2}; it is invariant in both directions, and countable because T has two inverse branches. Label it by S₃ and its complement by the trivial group. Both types are Aut-fixed, giving an exact nonconstant Baire-class-two encoding (the indicator of a countable union of closed points). The generic label overlooks E; membership of all positive integers in E is precisely the original Collatz problem.

## What a surviving construction must retain

Do not ask one residue-continuous discrete type to carry the entire dynamics. A lift can keep genuine nondiscrete residue tapes, or an archimedean height and ordered first-hit mark along with the discrete type. The arithmetic proof in section 1 uses free backward padding but does not make the orbit of a *given* positive integer descend. It neither proves Collatz nor excludes nontrivial finite abstract automorphism loops.
