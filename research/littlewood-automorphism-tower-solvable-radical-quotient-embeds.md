# Ordinary automorphism towers carry a canonically embedded radical-free quotient

The [hypercentral quotient comparison](https://github.com/eliottcassidy2000/math/blob/82b2f09d014745334feb8a9b403bdb2595933397/research/riemann-tower-fixed-terminal-hypercentral-quotient-saturation.md) gives a subquotient unconditionally, and an embedding after saturation. With the **solvable radical** R(G), no saturation is needed. For every transition G→Aut(G) the canonical inner map induces an injection
```
G/R(G)  →  Aut(G)/R(Aut(G)),
```
with normal image. Over an arbitrary finite number of true Aut steps the image is subnormal. Thus on a reverse ray to a fixed finite endpoint, all these quotient orders divide the endpoint's radical-free order and eventually stop changing. At that point the canonical maps identify the whole radical-free quotient, not merely its order. An unbounded register along that tail cannot grow in this quotient.

## Why the map descends, and why nothing else disappears

Let I=Inn(G), normal in A=Aut(G). Its radical R(I) is characteristic in I, hence a solvable normal subgroup of A, so R(I)≤R(A). Conversely I∩R(A) is solvable and normal in I, so it equals R(I). The quotient G→I has central kernel Z(G), which is solvable; preimages of solvable groups under this map are solvable. It follows that R(G) is exactly the preimage of R(I), giving the asserted injective map and normality. Iterate the injections. Along a fixed reverse ray they form a descending chain of embedded groups inside the terminal quotient, after transport by the composites. Finiteness forces that chain to stabilize.

In particular if an eventual terminal H is solvable, **every predecessor is solvable**. If H/R(H) is a nonabelian simple group, the radical-free quotient of any predecessor is either trivial or all of H/R(H): a nontrivial subnormal subgroup of a simple group must be the whole group. These are necessary restrictions, not classification of the possible radicals or a halting reduction.

## The radical-free quotient and hypercentral quotient answer different questions

Take G=D₈, the order-eight dihedral group. The radical-free quotient is trivial, so it cannot see either the center or the internal fixed type. Thus bounded radical-free order by itself gives no effective bound on first centerless entry, nor any memory decoder. Conversely, the decisive obstruction to replacing the [Jordan exponent compression](https://github.com/eliottcassidy2000/math/blob/ffe61632aba7588550db37d3df1a6f398d857657/research/littlewood-aut-excursion-irreversible-nonsolvable-barrier.md) with more ordinary steps is precisely that a nontrivial radical-free quotient has been planted and cannot be removed.

A useful next design test for the fixed-terminal proposal is to keep the transported quotient as a static control and ask where fresh mutable information could live: inside the solvable radical, in its action by the quotient, or in the extension data. Neither a readout of the quotient's order nor a fixed complete direct factor supplies the needed update. The original explicit finite-table compiler remains open.
