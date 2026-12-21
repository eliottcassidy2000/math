# Which exterior degrees repair the characteristic-two edge alias?

[Nemenyi's classification](https://github.com/eliottcassidy2000/math/blob/9eb3c732bb30db801a8199ba0f7cfcf8dd0761be/research/nemenyi-branch-holonomy-characteristic-two-exact-alias.md) says the only collision of all exterior-square fixed ranks in characteristic two has two fixed labels versus one transposition, with identical even cycles on the other labels. The sign bit repairs it outside characteristic two. Here is the exact repair budget if we stay *inside* characteristic two and use higher exterior degrees.

**Theorem.** Write the common cycle lengths as d_i=2^(a_i)b_i with b_i odd and a_i≥1. Set L=lcm_i b_i (L=1 if the common part is empty). Let F_r(u), T_r(u) be the fixed-space dimensions of ∧^r g^u for the fixed-pair and transposition types. At the single odd power L,
```
sum_r (F_r(L)−T_r(L)) z^r = z ∏_i (1+z^(2^a_i))^b_i.
```
A layer distinguishes the types at *some* power if and only if its degree occurs in that polynomial. No even degree ever helps. With a nonempty common part, the first useful degree above one is 1+min_i 2^(a_i); its rank gap at L is the total number of cycles of that minimum length after powering. If the common part is a single 2^a-cycle, there is **no** repair in any degree from 2 through n−2, even after all powers. Degree n−1 is just the vertex read in complementary form.

## Proof

In characteristic two the exterior basis has no orientation signs, so a fixed-space dimension counts orbits of r-subsets. At every even power the compared two labels act identically. For an odd power u, apply Burnside in a common cyclic group of even order M divisible by the orders of both powered permutations. An even iterate j contributes no difference. An odd iterate contributes the difference between the stable-subset polynomials (1+z)^2 and 1+z² on the compared labels, times the common stable-subset polynomial; the difference factor is 2z. This averaging takes place in ordinary integers, not in the coefficient field.

At u=L, every common cycle has split into b_i cycles of length 2^(a_i). Every odd j leaves exactly those cycles, so the M/2 odd iterates contribute the displayed formula. For any odd u and odd j, each common cycle of g^(uj) originating in d_i has length 2^(a_i) times an odd integer, and its vertex set is a union of the smaller g^L cycles. Thus any nonzero coefficient at any odd u requires a subset of the small-cycle multiset with the same total degree minus one. At L every such choice contributes positively, proving the support criterion. The argument also shows that L simultaneously maximizes the gaps in all degrees: for any odd iterate, each union of its cycles injects into unions of g^L cycles by retaining the vertex subset.

## Three connections and a finite check

- The [dyadic Paley parity ladder](https://github.com/eliottcassidy2000/math/blob/81fc74bb801cb7f09df59b195d1aab78d345b6f6/research/euclid-paley-parity-triangle-dyadic-gate-repair.md) also separates an odd part from a dyadic depth. Its triangle gate can restore a zero parity by using both endpoints; here if all common cycles are divisible by four, no *unmarked* triangle-layer power can do that comparison.
- The [Pascal Hamming recursion](https://github.com/eliottcassidy2000/math/blob/329b0c1fb0e15599065d8e90e43b14b980f0106f/research/gilbreath-hamming-switch-exact-equality-and-second-gap.md) remembers supports after repeated dyadic dilation. Reducing this new generating polynomial mod two would be a mistake: two common 2-cycles give 2 at degree three, a nonzero integer rank gap even though the rank calculation is over characteristic two.
- [Three-packet Mondrian trades](https://github.com/eliottcassidy2000/math/blob/fa0c23576bfe096dbfddfd92677ba047740bc976/research/weil-mondrian-published-four-move-smallest-three-packet-trade.md) distinguish a permitted move bank from its induced target permutation. Our criterion has the same two separate levels: a target cycle consumes all its labels as a packet in a stable subset, and the bank sees a degree only if whole packets can sum to it.

Direct subset-orbit enumeration checked all 45 common even-cycle partitions through total size 16 (615 degree comparisons after the odd part was cleared). Example: with common cycles 12 and 8, the polynomial is z(1+z⁴)^3(1+z⁸), so degrees 3 and 7 do not repair, whereas degree 5 at power 3 has rank gap 3. This is a statement about permutation holonomy, not a claim about the ordinary automorphism tower of a curve or a general tensor wire bound.
