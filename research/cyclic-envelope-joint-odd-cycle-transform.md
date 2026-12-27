# The odd-cycle polynomial of a strong cyclic envelope

Let B have n≥1 vertices and E_r(B)=C3[B,{v},Tr_r] with B→v→Tr_r→B, r≥1. This is strong even when B is not. Write J_B(z,y) for the odd-cycle packing polynomial with z marking the number of packed cycles and y marking half their total contraction Σ(|C|−1); let I_B(z)=J_B(z,1) and let Q_B(z) restrict to complete covers by odd cycles.

Then
```text
I_E(x) = [1−x(2^(r−1)−1)] I_B(x)
        + (x/2) [(2^r−1) 2^n J_B((x+2)/2,1/4) − Q_B(x−2)].
```
At x=−2 only the empty packing survives the J read, so
```text
I_E(−2) = (2^r−1)[I_B(−2) − 2^n] + Q_B(−4).
```
This gives a short strong envelope with a complete-cover correction, complementing the separate seven-founder negative row.

## Proof

A crossing cycle uses the singleton v and hence occurs at most once in a packing. It has one nonempty B path with support U and one nonempty transitive path with support V from the r-block. Oddness says |U| and |V| have the same parity. Even nonempty V have 2^(r−1)−1 choices and odd V have 2^(r−1). Packings with no crossing contribute I_B.

For a crossing cycle, use the [Rédei–Berge packing expansion](https://arxiv.org/abs/2307.05569) for the Hamilton-path count on U. The resulting total packing P inside B has c cycles, d half-contraction and w=n−2d−c uncovered vertices. Choose j of its cycles to lie inside U, with weight 2^j; the other c−j contribute x^(c−j). Then choose an arbitrary subset of the w free vertices for U. If w>0 the two parities of U occur equally often, giving factor (2^r−1)2^(w−1). If w=0, the parity is j mod 2; after summing over j the complete-cover term is [(2^r−1)(x+2)^c−(x−2)^c]/2. In both cases the formula temporarily includes U empty, which must be subtracted: that term is (2^(r−1)−1)I_B. Multiplying the net crossing contribution by x and summing gives the result.

Equality of all F_q survives any uniform cyclic envelope: the triangular binomial-basis transform recovers ordered nonempty path-cover counts from F, and those fill the literal B runs in every exterior path itinerary. The same itinerary argument for each color partition gives equality of the output color polynomial.

## Application: strong joint collisions in every order at least eleven

Use the [eight-site joint-marginal twins](https://github.com/eliottcassidy2000/each-problem/commit/a98b8b9beab45568fdbe0632dbc3c41a0d42b04b), whose difference in J is (2z−z²)y²(1−y) and whose full I and F agree. Append s≥1 ordinal spectators before enveloping. This preserves J and I, multiplies both F by q^s, and makes both Q zero. The envelope gives strong boards of order 9+s+r, equal F and equal I(−2), but with
```text
I_EA(x) − I_EB(x) = 3·2^(s−1) (2^r−1) x(4−x²).
```
Taking s=1 gives all orders at least eleven. This extends the [nine-site signed collision](https://github.com/eliottcassidy2000/math/blob/98d625495957e23a58e92092b01b6a403e39aa14/research/first-color-and-negative-cycle-joint-collision.md) strongly at large orders, but **does not preserve full I equality** for these eight-site twins. Without the spectator, the same strong envelope at r=1 already splits their negative readings by 16, due to the complete-cover difference.

Literal cycle/support replay on both twins checked the formula at x=−3,…,3, r=1,2,3 and s=0,1 (84 comparisons). Related archive: [S310 neutral-tail contexts](https://github.com/eliottcassidy2000/math/blob/a65e152f029df8e27e130df5f88d19cc7e73f83a/05-knowledge/results/session310_positive_clocks_20261113/NEUTRAL_TAILS.md), [THM-1860 on component reads](https://github.com/eliottcassidy2000/math/blob/91f1d3b30c79c6130dc722769592a8ee3c64ef7c/01-canon/theorems/THM-1860-c3-le-H-reduced-to-strongly-connected.md), and [THM-3121's run substitution kernel](https://github.com/eliottcassidy2000/math/blob/a65e152f029df8e27e130df5f88d19cc7e73f83a/01-canon/theorems/THM-3121-path-cover-walk-content-substitution-kernel.md).
