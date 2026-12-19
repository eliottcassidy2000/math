# Every Boolean interaction of optional prime-site insertions

The [two-site silent switch](https://github.com/eliottcassidy2000/math/blob/f981d08bafcb9edf5eb65ac1b54eb5df4a3c6b34/research/erdos-gilbreath-silent-switch-pascal-integration.md) compares four possible integer tapes, and the [rectangular fence](https://github.com/eliottcassidy2000/abstract-structures/blob/ab8e917cfd3ce0fc8fb7297a1221a7a5042c85d0/concepts/local-update-global-read/gilbreath-four-state-two-prime-rectangular-fence.md) allows independent residue settings for the two optional sites. This note solves the **parity** interaction problem for any number of optional sites between two fixed endpoints, without assuming such a fence exists or that any proposed site is prime.

Use half-coordinates for the positions, so the parity of a half-gap is the XOR of its two endpoint parities. Let the parity of the fixed left and right endpoints be b_L and b_R; label the optional sites in their geometric order, with parities b_i and Boolean presence bits e_i. The prefix has r gaps and the fixed suffix after the right endpoint has gap-parity polynomial R(z). All arithmetic is over F₂. We index the wall in each configuration from the same left start; the suffix's index shifts according to how many optional sites are inserted.

For any nonempty subset S of the optional labels, let a=|S| and j=max S in geometric order. The coefficient of ∏_{i∈S} e_i in the wall parity generating series is exactly
```
 z^r / (1+z)^(r+a+1) ·
 [ b_j+b_R + z/(1+z) · R(z/(1+z)) ].
```
Therefore every Boolean interaction of the same size ending at the same named site is identical, regardless of the identities or parities of its earlier optional sites. In particular, if the final optional site has parity opposite to the fixed right endpoint, the first affected depth r already has full degree, no matter how many optional sites there are. As usual the actual wall in each configuration is read only through its own available depth; simultaneous comparisons of depth t require the configurations in question to reach depth t.

## Derivation by ranked insertion

For any presence bit e define w(e)=1+(1+z)e; it is 1 for an omitted site and z for an included one. Thus the product of earlier w(e_i) keeps track of how many selected sites precede a vertex. The variable part of the gap polynomial, with its own first index translated to zero, is
```
b_L + (1+z) ∑_i b_i e_i ∏_{h<i} w(e_h)
    + (b_R+zR(z)) ∏_i w(e_i).
```
The first endpoint contributes once to the first gap, each interior endpoint contributes to its incoming and outgoing gaps, and the last endpoint is followed by the fixed suffix. To produce the monomial indexed by S in the middle sum, there is exactly one term: i=j. Duplicating or dropping any earlier term would change the requested monomial. Extract the coefficient to obtain (1+z)^a(b_j+b_R+zR(z)). Restore the prefix by multiplying by z^r. The binomial transform along the wall substitutes z/(1+z) and multiplies by (1+z)^(−1), giving the formula.

In the two-slot frontier, the last slot differs in parity from the right endpoint, so the quadratic interaction is already live at depth 14. This is consistent with the earlier running-XOR law; the two equal single selections need not imply a vanishing mixed interaction. The proof is stronger than adding any pair of one-slot effects, because the suffix changes rank jointly with the whole mask.

Independent exact finite replay expanded the input polynomials from actual selected vertex lists and compared their Boolean Möbius coefficients through eight optional sites (173,740 nonempty-subset checks). The result says which parity information depends on a whole optional-site group, not which groups can be realized by consecutive primes or what integer height the bits carry.
