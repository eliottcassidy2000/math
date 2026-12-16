# Closing a long signed Collatz ascent from a smaller source

This follows the [signed multiplication-table atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/856e86eb0c6ddfd7bbe3dc5c7eefceb8f86a1377/abstract-concepts/collatz-signed-table-overlap-and-return-quotient-spectrum.md), the [first pooled exit boundary](https://github.com/eliottcassidy2000/math/blob/d8020a23103c1d3806f9a5e464e3b94882da1d08/research/collatz-first-pooled-exit-prefix-lattice.md), and the [old smaller-source compiler](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/05-knowledge/results/collatz_bulk_descent_receipts_square_spine_height_code_20261209.md). The old one-edge inverse was limited to a rotation window; the constructions here let the comparator branch grow with the ascent. Neither requires a forward drop at the meeting. [Sabit independently found the double-exit splice and a one-exit class in parallel](https://app.slack.com/archives/C0CR5PHT4LR/p1797430570469429). This note adds the reduction to a single pair for every one-exit class and the resulting first-hit census.

## Two trailing even shortcuts always give a smaller-source join

Let T_s be the signed shortcut: x/2 for even x, (3x+s)/2 for odd x, with s=±1. For a maximal opening run of a≥3 odd shortcuts, write n=2^a m−s with m odd. Let b=v₂(3^a m−s), the number of even shortcuts immediately following the odd run. Pick the smaller odd seed

    y=(3n−s)/4=3·2^(a−2)m−s.

It takes a−2 odd shortcuts from y to w=3^(a−1)m−s. Since 3^a m−s=3w+2s, the exact parity of w/2 decides which diagrams can join.

* If b≥2, w/2 is odd; the two moves from w are E,O, and hit (3^a m−s)/4. This is the same integer reached from n immediately after its second trailing even shortcut. In symbols, T_s^a(y)=T_s^(a+2)(n). In the plus rail when a≥4, every forward value on this whole segment lies above n: the initial odd run increases and its last scanned value has slope (3/2)^a/4>1, with positive intercept.
* If b=1, w is divisible by 4. Write w=4k. The two branches reach k and 6k+s, respectively, after a shortcuts from y and a+1 from n. One more shortcut from 6k+s lands at 9k+2s. Thus the entire late-join problem for this particular y becomes a fixed pair (k,9k+2s), independent of the length a of the ascent.

For s=+1, every k≡46 mod 64 has T^6(k)=T^7(6k+1). On k=64u+46 both values are 27u+20. The traces, written in chronological shortcut parity, are 011100 from k and 1000001 from 6k+1. The minus rail has the reflected class k≡−46 mod 64 and the reflected affine identity, since T_−(x)=−T_+(−x). To obtain actual positive seeds with any fixed a, the only extra requirement is 3^(a−1) | 4k+s, independent of the dyadic phase by CRT. For example on the plus rail 183295 and 137471 first share the displayed endpoint 371594 after 18 and 16 shortcuts respectively, and all 18 positive-time values on the marked route exceed 183295. Both routes are integer routes in the same basin; a proof still needs a way to cover the starts with no such receipt.

## Exact finite census of the b=1 seam

For each dyadic cylinder at depth H, run the two affine maps on k=2^H u+r, starting with k and 9k+2s. Compare their complete affine forms after each step. If T_s^i(k)=T_s^j(6k+s) identically on a cylinder, slope comparison forces j=i+1 and one extra odd step on the k branch, because 2^(j−i) 3^(o_i−o_j)=6. Thus synchronous comparison after the initial odd step loses no affine joins. Isolated equalities of particular integers are not counted. The first successful depths form a prefix-free dyadic cover, not a count of every later place where routes already joined.

The first possible affine depth is 6. Through H=20 on the plus rail, 130276 of the 2^20 cylinders join; the minus rail has the same count by reflection. The first-hit counts at depths 6–20, all normalized to denominator 2^20, are

    16384 16384 12288 12288 10240 8704 7936 7168
    6720 6208 5792 5448 5148 4890 4678.

The condition b≥2 occupies exactly half of the starting cylinder at each fixed a≥3. Conditional on b=1, the k phase is uniform mod 2^20 by the odd CRT multiplier. These two explicit tests therefore cover 1/2+130276/2^21 = 56.21204…% of seeds at each fixed opening run length a≥3 (as a relative natural density). This is a guaranteed lower bound for this design, not an upper bound on all possible joins.

```python
H = 20
counts = [0] * (H+1)
for r in range(1 << H):
    # Actual vectors at depth i: (2**H * a*u / 2**i + b), similarly c,d.
    a,b,c,d = 1,r,9,9*r+2
    for i in range(H+1):
        if (a,b) == (c,d):
            counts[i] += 1
            break
        if i == H:
            break
        if b % 2:
            a,b = 3*a,3*b+1
        if d % 2:
            c,d = 3*c,3*d+1
        b //= 2
        d //= 2
assert counts[:6] == [0]*6 and sum(counts) == 130276
```

## First-hit boundary and literal table seams

A first crossing before three odds cannot be guaranteed, even allowing an arbitrarily long lead-up to the triple. For plus shortcuts the block 110 sends x+5 to 9(x+5)/8. For any L, the parity word (110)^L111 is realized by an unbounded positive dyadic cylinder: the block forces x≡−5 mod 8^L and the terminal triple adds three more bits. Every completed block is expanding and the steps within it only rise before the final even step. Thus the triple can arrive arbitrarily late without a previous coefficient crossing or actual drop. This uses the usual [Terras parity cylinder](https://www.cecm.sfu.ca/organics/papers/lagarias/paper/htmlo/node4-an.shtml); the special cylinder also follows by the displayed affine identity. The useful analogy with the [Zeckendorf–Ferrers marks](https://github.com/eliottcassidy2000/math/blob/7bde967677482b7f4c60e4ed8afac927465eebb1/research/zeckendorf-ferrers-dyadic-width-precision-carry-aliases.md) is that collapsing to an endpoint drops the chronological cut; here the terminal triple and the two equality checks remain attached to their own addresses. The lift at fixed a is a dyadic branch tree for k with an independent ternary guard 3^(a−1)|4k+s; the CRT pairing is literal, unlike an identification with the [Berggren tree](https://github.com/eliottcassidy2000/math/blob/7bde967677482b7f4c60e4ed8afac927465eebb1/research/pythagorean-ternary-tree-rational-unit-components-and-moore-veto.md).

For the actual graph give each signed vertex (s,x) its outgoing board M=4x+s, leading to (s,F_s(x)) for the *unshortened* step, and a shared zero vertex with size-one loop. This gives outdegree exactly one and globally distinct positive arc sizes. Glue the coordinate-labeled multiplication tables on the unwrapped positive wedge ab<min(M,M′) for consecutive tables (consecutive moduli are coprime). On the minus rail 3,7,11,15 carry the four stated steps. The positive-cycle sizes under this disjoint labeling are 5,17,9; 3,15,7 describe that same cycle in a second chart 4x−1 and cannot simultaneously be its globally distinct arc sizes and the negative arc sizes. A shadow label can display both conventions without creating a second outgoing edge.

There is a single literal read for *exact endpoint equality*. For a target M≥7, mark row 3 at column c=ceil(M/3), with product P=3c. On any odd board on which the marked cell is present within the centered wedge, M′≥2c+1. If its least residue is P−M then M′ divides M and M′>M/2, forcing M′=M. The target board does show the cell and the residue. Thus one marked wrapped cell matches both branches at the same named vertex, rather than confusing agreement modulo a predetermined odd wheel for a join. The height boundary stays separate: the earlier [moving unwrapped cell](https://github.com/eliottcassidy2000/abstract-structures/blob/1d6b88a9585d84e690c7aac7cc380b2538cb35c4/abstract-concepts/collatz-strong-tournament-motif-alias-and-moving-wrap-certificate.md) compares each later vertex with the seed, using a cell chosen at the seed rather than at the target.
