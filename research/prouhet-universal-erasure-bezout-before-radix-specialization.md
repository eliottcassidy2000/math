# Robust Prouhet recovery already holds over the integer polynomial ring

The [all-order erasure library](https://github.com/eliottcassidy2000/abstract-structures/blob/69f8e2b76a0056097e644a33739d2b81a3aa0ec7/abstract-concepts/prouhet-all-order-asymptotically-optimal-two-switch-library.md) and [anchor occupancy theorem](https://github.com/eliottcassidy2000/math/blob/f8e724e81c736e66fdaa0f478de5d1efddb76ab1/research/prouhet-literal-gcd-erasure-anchor-congestion.md) recover the literal gcd in every integer radix. For these step-product libraries, the same recovery can be done **before a radix is chosen**, by integer-polynomial coefficients. This also identifies exactly the lost factor from translated marks.

Let F=z^u∏_(i=1)^k(1−z^(a_i)) and G=z^v∏_(j=1)^k(1−z^(b_j)), with gcd(a_i,b_j)=1 for all cross-family step pairs. In Z[z] their generated ideal is precisely
```
(F,G) = ( z^min(u,v) (1−z)^k ).
```
In particular, one anchored survivor is enough to recover (1−z)^k by a universal polynomial combination of the two surviving reads, valid on specialization into **any commutative ring**. A translation of both surviving switches loses exactly the lower translation power in this ideal. This is stronger than the assertion of equality of gcds at positive integer radices.

## Integral certificate

Write [n]=1+z+...+z^(n−1). Over Z[z], [a+c]=[a]+z^a[c]. Exchanging the two lengths and subtracting the smaller from the larger is therefore an ideal-preserving Euclidean step: ([a+c],[c])=([a],[c]). Iterating gives ([a],[c])=([gcd(a,c)]). If the lengths are coprime, the final generator is [1]=1, with no division of coefficients.

Products of the two families remain comaximal because every cross factor pair is comaximal. One direct constructive rule is: if 1=A F+B G and 1=C F+D H, multiplying the two identities yields 1 as a sum of a multiple of F and a multiple of GH. First combine a fixed first-family factor with the whole second product, then combine the first-family factors in the same way. This builds a finite universal Bézout certificate. The quotient factors all have constant term 1, making them comaximal with z. After factoring out the shared z^min(u,v), at least one of the residual quotients starts at degree zero. Apply the same product rule including the other residual translation power to finish the identity. The reverse containment is just common divisibility.

For the robust library of f+1 companions and one sparse switch, after deleting at most f switches retain any anchored companion and one other surviving switch. Their cross-family steps are coprime even when the shared step 1 occurs. The resulting two-input Bézout decoder works symbolically for that labeled surviving pair. If no surviving switch is anchored, restrict to its minimum placement and recover the same common factor multiplied by that placement power. The construction does not require simultaneous editing of overlapping supports.

A caveat about other libraries: knowing the pointwise gcd for all integer b does not automatically give a polynomial Bézout decoder. For instance z²+z+1 and z²+z+3 differ by 2 and always evaluate to odd numbers, so their integer gcd is one at every integer b. But their ideal is proper over Z[z], as reducing modulo 2 gives the same nonconstant polynomial for both. The step-family Euclidean identity is doing additional work here. No prime-weighted estimate follows.
