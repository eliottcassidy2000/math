# Fixed exterior edges freeze the entire five-packet graph

In the 90-site mod-five equality layout, retaining the two coverage banks alone gives a [41-packet threshold for a hidden cross trade](https://github.com/eliottcassidy2000/abstract-structures/blob/ca0a31cc15a3e33885d05b1a70cf090527b16419/abstract-concepts/moore57-support90-cross-packet-hidden-trade-41-and-gilbreath-carry.md). If every edge outside the induced five-packet set T is kept, the entire induced graph on T is unique, even if both the cross-sign and same-sign adjacencies are allowed to change. This is a conditional completion test, not an exclusion of the equality layout or of Moore-57.

## A fixed-outside trade lemma

Let A and A' be two degree-k Moore graphs of diameter two on the same named vertices. Suppose their adjacency matrices agree outside E×E for some editable set E. In a row v, write L_v and G_v for its lost and gained neighbors. Regularity makes these sets equally large. For every lost edge vu,
```
|G_v| ≥ deg_(outside E)(u),    |G_u| ≥ deg_(outside E)(v).
```
Indeed, fix any outside neighbor w of u. The v,w entry of A²+A is fixed by the Moore equation; A_vw itself has not changed. All edges incident to w are fixed, whereas row v changes only on L_v and G_v. Therefore the lost and gained neighbors of v have the same number of contacts with w. Since u was lost, at least one gained neighbor also touches w. Two distinct lost/gained sites u and g can have at most one common neighbor in A by the no-four-cycle rule. Thus the outside neighbors of u require distinct gains. Interchanging u and v gives the second inequality.

In particular a maximum internal editable degree below k/2 forces uniqueness: every lost vertex would demand more gains at its partner than that partner has internal edges to lose. This result uses the named fixed contacts, not their total as a projected Gram. It is the same distinction as keeping the actual interval endpoints in a Gilbreath fault cut.

## Apply it to the equality-word packets

Every five-packet has five support neighbors. By the [signed packet degree table](https://github.com/eliottcassidy2000/math/blob/6bc0932b0be7cae180af063df15453d935005da8/research/moore57-mod-five-equality-five-packet-edge-budget.md), it also has (30−5a) two-packet neighbors, (19+3a) zero-packet neighbors, and (2a+3) five-packet neighbors, with (a≤6). Thus, for (E=T), its internal degree is at most 15 and its fixed outside degree is at least 42. A lost edge would require 42 gains in a row that can lose at most 15. This excludes every nontrivial trade contained in T×T. In the cross-only variant the available losses per row are at most nine, making the gap larger still.

A hidden 41-packet change with preserved masks, if realizable, consequently cannot keep every exterior adjacency on these same named vertices. This is stronger than the 41 lower bound under an explicitly stronger hypothesis; it says nothing about uniqueness from the bare two-packet grid or the two masks alone.
