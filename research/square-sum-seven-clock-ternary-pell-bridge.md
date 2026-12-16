# A square-sum bridge on the seven-clock

Put H_k=7·3^k and (a_k,b_k)=((H_k−1)/2,(H_k+1)/2). Then (3,4),(10,11),(31,32) are the first three rows, and the two marked endpoints evolve by a↦3a+1 and b↦3b−1. These are exactly the *unhalved* positive plus and minus Collatz numerators, on their appropriate odd inputs; they are not both legal Collatz steps on each rung. For the shortcut + map, k even gives (T(a),T(b))=((3H−1)/4,(H+1)/4) and k odd gives ((H−1)/4,(3H+5)/4). The parity swap explains why simply iterating the ladder is not a descent proof.

## An exact square-sum theorem with a quadratic-prime boundary

Let G_N have vertices 1,…,N, distinct x,y adjacent iff x+y is a square. For every even rung k=2r≥2 the adjacent halves have a shortest three-edge path already in **G_(b_k)**:
```
 a_k → (3^(2r)+1)/2 → (3^(2r)−1)/2 → b_k .
```
The three edge sums are (2·3^r)²,(3^r)²,(2·3^r)². For r=1 this is precisely 31→5→4→32, using 36,9,36. It is the scaled identity 2·2²−1²=7, translated back to adjacent integer endpoints. The path is shortest in any board containing it: the direct sum H_k has odd valuation at 7, and a common neighbor would make two positive squares differ by 1.

Conversely a mirrored three-edge path, meaning that the two outer sums equal the same square s², forces middle vertices j and j−1. If the middle sum is m² then 2s²−m²=H_k. Modulo 3, the only solution of 2s²≡m² is s≡m≡0; equivalently 3 is inert for the norm of Q(√2). Dividing by 9 inductively proves its v₃ is even. Thus **no odd rung admits a mirrored three-edge path at any board size**, even though asymmetric paths can exist. This does not forbid every short path on odd rungs.

Finite controls: on the minimum board G_b the first two pairs are disconnected. Increasing the board, both first connect at N=13: 3→13→12→4 and 10→6→3→13→12→4→5→11. Through N=12, the lower endpoint is in the component {1,3,6,8,10} once N≥10; before N=10 the component of 3 is a subset, and 4 is separate. At N=11 and 12 the component of 11 is {5,11,4,12} truncated to the available vertices. Meanwhile the rung-2 bridge exists already at N=32, the smallest board containing its endpoints.

## What automatic primitive-prime and tournament tests see

63=2⁶−1=3²·7 is the [Bang–Zsigmondy exception](https://arxiv.org/abs/2011.06136): the prime 3 reads order two for doubling, and 7 reads order three, so neither reads order six. On the half-ladder 63 is the unique such exception beyond exponent one, but its square-sum path uses a different mechanism: the exponent of 3 is even in the quadratic norm. The same bridge works at 567, 5103, and all later even rungs, which need not be Mersenne numbers. Thus the marked 63 event is a meeting of two distinct structural tests, not an equivalence.

For the [Chan–Pak spectrum](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17), the known holes 7 and 21 do not persist at 63, and multiplying by 3 is physical after the first realization. One eight-vertex witness uses out-neighbor masks [18,20,41,243,4,19,55,119] (bit j means an arc to j, zero-based). The Hamilton path ending counts are [10,19,1,1,24,5,2,1]: use D({j},j)=1 and extend D(S,i) to D(S∪{j},j) along every allowed unused arc. These sum to 63. Joining a directed three-cycle after the current tournament multiplies the path count by 3, since all cross-arcs point forward and a Hamilton path must visit each block consecutively. This realizes every H_k for k≥2, whereas the mirrored square-sum bridge sees exactly the even rungs (apart from initial small board questions). These contrasting closures are the useful cross-check: a true tournament realization at later odd rungs is not evidence of a symmetric square-sum repair there.
