# Cyclic class clocks: exact cost of turning transport into a tournament

The [discriminant-23 triangle](./farey-discriminant-23-oriented-three-state-tournament.md) and [discriminant-47 five-state clock](./first-25-farey-discriminant-47-oriented-five-clock.md) have actual cyclic ideal transport. The [Farey relative-unit test](./first-25-farey-perspectives-frobenius-prufer-carries.md) gives the corresponding changes of generator. Here is the exact amount of generator information one must keep to obtain a translation-invariant *complete* orientation, as opposed to just the directed cycle of a chosen generator.

## Exact symmetry criterion

Let G be any finite abelian group of odd order, and let H act by automorphisms. A translation-invariant tournament chooses one of g and −g for every nonzero difference. It can be H-invariant **if and only if H has odd order**. If H is odd, its orbits of nonzero differences can be paired with their negatives: no odd-order automorphism can carry g to −g. Choose one orbit in each pair. If H has even order, take a nonidentity involution h in H and an x with h(x)≠x. Then g=h(x)−x is nonzero and h(g)=−g, contradicting any invariant orientation.

Thus even perfect knowledge of the unmarked class clock and its origin does not give an orientation invariant under all changes of generator. The marked rotation is a valid transport; forgetting it is an actual quotient of information.

## The exact first-25 frame budget

For G=Z/n with odd n, its multiplier group U_n is abelian and has a unique odd Hall subgroup H_n. This is the largest allowable multiplier symmetry. Every H_n-invariant tournament has stabilizer exactly H_n, since any larger subgroup has even order. Consequently the number of frames in its multiplier orbit is the 2-part of φ(n).

For each order d>1 dividing n, reduction U_n→U_d is onto and sends H_n onto the odd Hall subgroup of U_d. So the order-d differences split into φ(d)_2 orbits under H_n, where subscript 2 means the largest power of two dividing the integer. Pairing by negation gives

    labelled maximal-symmetry choices = 2^( (sum over d|n, d>1 of φ(d)_2)/2 ).

The final column divides by the multiplier orbit size. It is multiplier equivalence, not a claim that unrelated permutations could never identify two Cayley graphs.

| clock n | maximal odd symmetry order | generator frames | labelled choices | multiplier classes |
|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | 1 | 1 |
| 3 | 1 | 2 | 2 | 1 |
| 5 | 1 | 4 | 4 | 1 |
| 7 | 3 | 2 | 2 | 1 |
| 9 | 3 | 2 | 4 | 2 |
| 11 | 5 | 2 | 2 | 1 |
| 13 | 3 | 4 | 4 | 1 |
| 15 | 1 | 8 | 128 | 16 |
| 17 | 1 | 16 | 256 | 16 |
| 19 | 9 | 2 | 2 | 1 |
| 21 | 3 | 4 | 16 | 4 |
| 23 | 11 | 2 | 2 | 1 |
| 25 | 5 | 4 | 16 | 4 |

An even clock cannot support any translation-invariant tournament: its nonzero element n/2 equals its own negative. For the first-25 odd clocks, going 3→5 doubles the generator-frame cost, from 2 to 4. At 7 it drops back to 2 because a subgroup of order 3 can be kept. In particular the familiar square-multiplier Paley rule works at primes 3 mod 4, but cannot work at prime 5, where a square multiplier itself reverses a difference. The five-state rotation in the discriminant-47 calculation is genuine; a generator-free tournament on that clock is a different demand.

## Read precisely the needed residue, not the full operator

For odd n, the kernel of U_n→U_rad(n) has order ∏_(p^a||n) p^(a−1), which is odd. It lies in H_n. Moreover reduction identifies the entire quotient U_n/H_n with U_rad(n)/H_rad(n). Thus to distinguish the multiplier **frame** of a chosen maximal-symmetry tournament, only the first residue digit at each prime is needed. For n=25, mod 5 already reads its four frames; the full Frobenius exponent operator from the Farey atlas needs precision 6 to distinguish all twenty unit labels. This is the exact distinction between preserving the orientation information and retaining every underlying transport.
