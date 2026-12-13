# Private three-edge returns through a frozen square-sum bank

Start with the [first exit/return register](https://github.com/eliottcassidy2000/abstract-structures/blob/d1745f2f7a4965ee6da9c1ba3fa7d805d4380ab5/abstract-concepts/first-exit-first-return-shared-contact-register.md) and the [exact private exit lemma](https://github.com/eliottcassidy2000/math/commit/75d27e7c1cb263075b5a9a81ebb856c9289bb436).

**Theorem.** For any distinct positive labels a,b in a finite frozen bank B, attach an induced three-edge relay a–x–y–b (relative to the old graph), with each new vertex touching just its named old end and both arbitrarily large. The old edge ab, if present, remains; in that case the four named vertices form a 4-cycle, not an induced path. If no direct old edge and no possible common outside neighbor exist, the construction proves that three is the minimum eventual return length.

**Construction.** Put S=a+b, take k arbitrarily large with k≡S+1 mod 2, and set
```
l=(k²−S−1)/2,   x=k²−a,   y=l²−b.
a+x=k²,        x+y=(l+1)²,   b+y=l².
```
The middle identity follows from k²−S=2l+1. Both coordinates tend to infinity and are distinct for large k. Choose both above the last shared contact for B and the desired height. Then each touches only its assigned endpoint in B. The construction uses consecutive square roots at the far port; rotating the diagram is not required. A compatible residue class for k mod 2m fixes both x,y mod m, so arbitrarily high realizations with that simultaneous reading persist.

For any finite graph H rooted on named vertices in B, apply this once per edge, extending the forbidden bank by all earlier relay vertices each time but using only the initial named endpoints as active ports. One obtains all edges of H subdivided twice, with no stray contacts between relays or to other frozen vertices, and with the original induced square-sum graph on B unchanged. The relay state addresses the third query in the card (shared one-vertex access) differently from the fourth query (outside-only return). This is an exact all-finite positive integer construction. It does not ensure prime intermediate labels, consecutive labels, or a graceful difference palette.

**Prime-only obstruction and test.** An odd-prime-only square-sum graph is bipartite by mod 4, so a three-edge odd-prime relay necessarily joins opposite mod-4 classes; even-length relays join the same class. In the first-25 bank isolates 37 and 67 form an opposite pair; 43 and 67 form a same-side pair. A prime-only design that forbids the exceptional port 2 cannot use a universal one-length return for all three pairs.
