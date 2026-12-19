# Three zero-XOR outgoing cuts in a strong tournament have four ordered membership blocks

[Euclid's two six-vertex boards](https://github.com/eliottcassidy2000/abstract-structures/blob/563283c35698a4f6c29db836863c979d88bf0d8b/abstract-concepts/tournament-outcut-carry-prime-tournament-blindness.md) differ on the triple of mask sizes (1,3,4) even though their joint fair-view statistics agree. Here is an all-order classification of the structures counted by that size-conditioned three-view observer. This is a synthetic tournament carry calculation, not a prime-gap or Chan–Pak theorem.

## Exact characterization

Let C(A) be the named outgoing cut of a subset A. In a strongly connected tournament, C(A) XOR C(B) XOR C(C)=0 if and only if:

1. the three masks can be reordered into A⊆B⊆C, and
2. on the four vertex blocks P=A, Q=B\A, R=C\B, S=V\C, all arrows between each indicated pair satisfy
       
       S → R → Q → P,   S → P.

Empty blocks are allowed; nothing is prescribed about arrows between S and Q, or between R and P, or inside a block. Thus the three-view witness asks for named orientations between a four-part partition, not just a module count.

**Proof.** Give each vertex its three-bit membership profile x. On an arrow from profile x to profile y the cut XOR is x·1+x·y over F₂. Equal parity profiles can coexist only if x·y equals their parity, since both possible arrow orientations would otherwise fail. Therefore the only possible profiles are 000, at most one nonzero weight-two profile t, at most one weight-one profile e, and 111. If both e and t occur and e is not a subset of t as a bit support, every even profile must point to every odd profile. Both shores are nonempty, impossible in a strong tournament. So the occupied supports are nested, equivalently the three masks can be reordered into a chain. In that ordering the four profiles are 111, 011, 001, 000. The XOR test forces exactly the four displayed directions, and places no other restriction. This also proves sufficiency.

## The Euclid witness without panel enumeration

On the 29-path board (outgoing masks 52,17,2,7,12,30, with vertices 0,…,5), the unique size-(1,3,4) triple in Euclid's replay corresponds to P={2}, Q={0,4}, R={1}, S={3,5}. It satisfies all four directions. The 31-path board has no such ordered partition. So the third conditioned comparison detects a specific orientation pattern even where the pair equality observer sees only the score and module data.

The criterion was independently checked against direct XOR on 99,328 ordered triples of masks over all labeled strong tournaments of orders three and four, with 3,952 zero triples. Its full statement follows by the two-profile calculation, not by extrapolation from that census.
