# Odd-cycle overlap transfer and a context-independent gain-two switch

**Status:** exact recursion for a shared vertex with uniformly ordered blocks; explicit strong switching pair and a family divisible by 7. Not an eventual covering theorem.

## Set-up and data at an overlap

Take tournaments on blocks of vertices U_1,...,U_k, all disjoint, and a single shared vertex v. Between blocks orient all arcs from U_i to U_j for i<j. Arbitrarily orient arcs from v to each U_i, and write B_i for U_i plus v. This is a class of completions of overlapping pieces, not every decomposition in Busch's lemma. Within each block write H(U_i)=h_i. Set H(empty)=1.

For a nonempty simple directed path P inside U_i use weight H(U_i−V(P)) and sign t^|V(P)|, with t=+1 or -1. Write:

- L_i(t) for the sum over paths whose first vertex is beaten by v;
- R_i(t) for the sum over paths whose last vertex beats v;
- D_i(t) for the sum subject to both conditions;
- G_i(t) for the sum over all paths, also including the empty path of weight h_i.

A singleton path is allowed. We use L_+, L_- and so on for the evaluations at ±1, and d_i=D_i(+1)+D_i(-1)=H(B_i)-h_i. The last equality follows from the [Grinberg–Stanley formula](https://arxiv.org/abs/2307.05569): a packing containing v has exactly one odd cycle through v, given by a nonempty even-vertex path that satisfies both endpoint conditions. The other cycles, disjoint from the path, contribute H(U_i−V(P)). The factor two for the v-cycle is exactly the parity projector 1+(-1)^|V(P)|.

### Signed cancellation at every nonempty intermediate block

The complete path sum simplifies without analyzing individual paths. Put w(Q)=2^|Q| for a vertex-disjoint packing Q of directed odd cycles, and let s(Q) count unused vertices. Then

    G(t) = sum_{S ⊆ U} t^|S| H(U[S]) H(U−S)
         = sum_Q w(Q) (1+t)^s(Q) ∏_{C ∈ Q} (1+t^|C|).

The first equality groups paths by their occupied set. For the second, expand each H in the odd-cycle identity and allocate every cycle, and every unused vertex, to one of the two sides independently. Thus **G(-1)=0 whenever U is nonempty**, and G(+1)=sum_Q 4^|Q| 2^s(Q). This is an exact cancellation between two allocations of any one odd cycle or unused vertex, not an estimate on the number of cycles. When a cross cycle starts and ends in blocks with at least one whole block between them, its signed contribution vanishes after summing over that intervening block, including the choice to skip it.

## The four-state recursion

For a prefix of blocks let Z be H after deleting v, F_± its weights of paths that start out of v and stay in the prefix (v itself not counted in the parity), and H its full Hamiltonian path count with v. Start with (Z,F_+,F_-,H)=(1,0,0,1). Appending a nonempty block U carrying the data above gives

    Z'   = h Z
    F_+' = G(+) F_+ + L(+) Z
    F_-' = L(-) Z
    H'   = h H + d Z + R(+) F_+ + R(-) F_- .

Here cycles not containing v never cross the between-block arrows. A cycle containing v visits a forward sequence of blocks after stepping out of v; within each it uses a single directed path. In the final line it either stays in the prefix, stays in the new block, or joins an open path in the prefix to a path returning to v in the new block. The complement factors over blocks. The calculation for F follows the same split with an unrestricted final path, including the empty choice. The signed state remembers just the most recent block, not the entire prefix. Matrix multiplication makes this recursion associative.

For two pieces A and B meeting at v, with all arcs A−v→B−v, the total weight of crossing packings and the excess over H(A)H(B) are therefore

    C_cross = L_A(+) R_B(+) + L_A(-) R_B(-),
    E       = L_A(+) R_B(+) + L_A(-) R_B(-) - d_A d_B.

The subtraction removes the fictitious choice of two cycles that both use v. Only the parity correction and this collision subtraction can lower the unsigned crossing term. This refines the crossing-weight balance in [Odd-cycle order spectrum](chanpak_odd_cycle_order_spectrum_20261209.md). As a check, two cyclic triangles in this gluing have h=1, L(+)=R(+)=2, L(-)=R(-)=0 and d=2 in each piece. The four units of crossing packing weight repair exactly the four units lost to colliding at v, so E=0 and H=9. For three such triangles the recursion gives H=31, not 27: already the nonadjacent crossing has no signed correction. Opposite cross arrows just exchange the roles of the blocks. Mixed, nonuniform cross arrows can carry alternating paths between blocks and require more endpoint information.

## A strong gain-two switch that survives further overlaps

A block profile is (h,G(+),L(+),R(+),L(-),R(-),d). On the five-vertex core whose outgoing row masks are (6,12,24,17,3), flip the set of vertices beaten by v from {0,1} to {0,2}. This means changing two incidences at v while keeping every core arc the same. The profiles are

    {0,1}: (15,120,42,63,-6,-9,26)
    {0,2}: (15,120,42,63,-6,-9,28).

A mask uses bit j for an arc to vertex j, numbered from zero. The core has spanning directed cycle 0→1→2→3→4→0. In both choices v has an in- and an out-neighbor, so the two pointed tournaments are strong. Their own counts are 41 and 43. The differences are entirely local: neither positive nor signed open-path state changes, and no crossing weight changes in any uniformly ordered context. In the recursion the change is exactly 2 times the product of h_j for all other blocks. In particular the gain is **exactly 2** through any number of transitive blocks before and after the switch.

For a concrete strong family, append k>=1 singleton blocks all beating v. The new vertices are reachable from the strong original block and return to it through v. The switch gives

    H_low(k)  = 42*2^k + 5,
    H_high(k) = 42*2^k + 7 = 7(6*2^k+1).

Indeed the first appended vertex adds 42−(-6)=48; later ones add the open weight 42*2^(j−1) in step j, while the negative state has been reset to zero. Thus every order n>=7 has a strong pair of counts two apart, with the upper one divisible by 7. This is only one sparse family; primality of 6*2^k+1 is not asserted. Some values, such as 91 and 343, do hit the special prime-indexed family from the order-spectrum reduction.

There is a limitation to directly iterating these switches. A block with h=1 is transitive and G(+)=2^|U|; L(+) is precisely the binary encoding sum_i x_i 2^(|U|−i) of its hub orientations in transitive order. Its profile without d already determines d. So a neutral-gain switch cannot come from a transitive core. Using k copies of the displayed switch therefore rescales each independent two-step increment to 2*15^(k−1), not to a dense run of counts. To get full coverage one needs edits exchanging boundary messages (not just holding them fixed), or completions with nonuniform arrows. For the uniform class, the four-state recurrence gives an exact integer reachability test for candidate moves; no interpolation principle for every odd output is supplied.

## Replay for the displayed pair

For each starting vertex f, enumerate directed paths recursively, marking a bit for each used vertex. Let h[S] be the tally of paths with occupied set S, with h[empty]=1. For each recorded path P multiply by h[U−V(P)]. Add this weight to G(+), and to the two endpoint sums when their respective condition is satisfied; use the sign (-1)^|V(P)| for their signed columns. Add twice its weight to d when both conditions hold and |V(P)| is even. Include h[U] as the empty contribution in G(+). This calculation gives the two tuples above. The reduction concerns ordinary tournaments and uses no tied arcs.
