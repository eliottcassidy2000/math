# Independent clock products do not need opposite reserves

**Theorem.** Let g be the product of pairwise coprime odd moduli g_i. Suppose their doubling orders are odd and pairwise coprime. If the Schur packing on every factor uses floor(O_i/3) triples, then the product uses floor(O/3), where O+1=∏(O_i+1). **No sign assumption is needed on either of the two possible unmatched classes in a factor.** In particular no repacking of a supplied sharp local witness is needed. This removes the reserve hypothesis from [Hadamard's product theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/f978bb98a6a9924713a5e6dc10d21eb1cb15ab91).

## Collapse any two small residual alphabets

Represent an orbit by its tuple of local classes, including zero. CRT on the moduli combines literal equations, and CRT on the pairwise coprime doubling periods makes each class tuple exactly one global orbit. Partition away full local triples one coordinate at a time: in every unchanged coordinate use representatives b+b=2b, so its class is unchanged in all three entries. The residual product is made of alphabets of size 1, 2 or 3, each containing zero.

Merge two residual alphabets after tiling away all but zero and at most two other states. This needs only the cross `(x,0)+(0,y)=(x,y)`, and not `x+(-x)=0`:

| Sizes | Disjoint triples | Nonzero states kept |
| --- | --- | --- |
| 2 × 2 | `(x,0),(0,y),(x,y)` | none |
| 3 × 2 | `(x,0),(0,y),(x,y)` | `(x′,0),(x′,y)` |
| 3 × 3 | `(x,0),(0,y),(x,y)` and `(x′,0),(0,y′),(x′,y′)` | `(x,y′),(x′,y)` |

A size-one factor is inert. Lift each displayed triple through any fixed tuple of the other residual coordinates, again with b+b=2b. The block formed by the two coordinates is now a single alphabet. Its retained states need not have additive relations between themselves: the next merge still uses only addition to zero and the fact that doubling stays in the same class. This is why it is safe to keep these explicit states rather than look for a better symmetric pair. Iterate until there are at most two nonzero points. Every discarded set was a disjoint triple, so the bound by cardinality is reached.

Example with genuinely non-opposite reserves: modulo 73 (odd order 9), the triples `1+5=6` and `9+13=22` leave classes with least representatives 17 and 25. The opposite to 17 has least representative 5, not 25. Pair with any independent sharp factor or use this very pair of reserves as input to the merge.

The [short-hop charge bound](https://github.com/eliottcassidy2000/math/commit/5813ae3adf3ccc94f16ac886cf287054caeb969f) therefore gives the same sharp three- and four-hop route formula for all such products. If local periods share a factor, one global orbit does not in general correspond to a whole CRT tuple, so the proof cannot discard the relative phase.
