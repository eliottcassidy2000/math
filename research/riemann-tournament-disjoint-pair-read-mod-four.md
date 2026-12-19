# The Petersen disjoint-pair read repeats modulo four

[Fermat's three-to-five disjoint-pair comparison](https://github.com/eliottcassidy2000/math/blob/a22ffcddeb590264a94224df822f3f070b1b88c5/research/fermat-cubic-parity-petersen-metagraph-cut-cycle.md) has an exact all-size extension. For n≥2 put a binary mark x_e on each unordered edge of K_n (for example, which tournament arcs were flipped). Define T x on edge ij by summing the marks on edges disjoint from ij. Write B for the vertex-edge incidence map over F₂, d=Bx, s for the sum of edge marks, and 1_E for all edge marks. Then
```
(Tx)_ij = x_ij+d_i+d_j+s,
T = I + B^t B + J_E.
```
The term x_ij corrects the double count when removing the incident edges, and J_E x=s·1_E. The exact kernel is:

| n mod 4 | kernel |
|---|---|
| 0 | 0 |
| 1 | cut space |
| 2 | the all-edge line |
| 3 | cut space plus the all-edge line (direct sum) |

For odd n, B B^t=I+J_V. Every cut is killed: the remaining n−2 sites are odd, and a cut on an odd number of sites has an even number of edges. Each x splits uniquely into a cut and a cycle x+B^t Bx, because d has even sum and B B^t acts identically on such d. On cycles, T=I+J_E. The all-edge word is itself a cycle for odd n, and its total s is odd exactly for n≡3. This is the only extra kernel direction. Thus at n=3 the entire read vanishes, at 5 it keeps the six cycle coordinates, and at 7 it loses exactly one global cycle bit in addition to the cuts. At 9 the full cycle sector is again retained.

For even n, B B^t=J_V and B 1_E=1_V. Therefore BTx=d+s·1_V since d has even sum. If Tx=0, then d=s·1_V, so B^t d=0 and the displayed formula gives x=s·1_E. That all-edge word is killed iff binom(n−2,2) is even, exactly n≡2 mod 4 (including n=2).

For odd n≡3, adding a single total-cycle-parity read repairs the lost direction; for even n≡2 the same total-edge read repairs the lost direction. In both cases |E| is odd. For odd n≡1, no extra read is needed after the cut quotient. This is not a result about which bits are measurable after forgetting all labels, nor a Fermat-prime proof. It explains exactly why the Petersen read at five does not keep improving monotonically as the tournament gets larger.
