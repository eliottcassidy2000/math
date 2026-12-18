# Exact Petersen overflow across two cloned sites

Starting from the [critical projective core](https://github.com/eliottcassidy2000/math/blob/d33d19e2b32a34c5385077d0cb8e4fe966803273/research/tournament-triangle-critical-threshold-two-obstructions.md) on 3q old vertices (q even), preserve the old active omissions and the cap q. Adjoin a new labels cloning one site and b cloning a different site. That fixes the bits from each new label to the old vertices up to gauge, but **does not** fix the new-new bits. The minimum number of retained active reports is exactly

    5(a+b)(q/2)² + q min(a,b) max(0,max(a,b)−q).

This extends the [zero-overflow occupancy condition](https://github.com/eliottcassidy2000/math/blob/8e12223212ee7ad54bad779ac81e70eedf58cce5/research/tournament-critical-apex-equality-projective-occupancies.md) to an exact cost, not just a test for equality. It is conditional on the specified old-to-new clone patterns.

## Even changing new-new bits cannot buy a cheaper extension

Each new label has exactly 5(q/2)² unavoidable one-new reports. For the cross pairs of new labels at different sites, let f be the number whose bit differs from the canonical clone pattern. Let C be the q old vertices at the two sites completing the chosen site pair to a projective face. A canonical cross pair activates exactly C; a flipped cross pair activates precisely the 2q old vertices outside C. Consequently each flipped pair forces q retained reports outside C, by its own pair cap.

Assume a≤b. Fix an old vertex c in C. At each of the a new vertices in the smaller shore, the pair with c has b−f_x active triangles from canonical cross pairs, where f_x counts the flipped cross pairs at that vertex. Its omissions cannot exceed q. Counting distinct reports gives at least a(b−q)−f retained triangles through each c, hence at least q[a(b−q)−f] in C. The bound remains safe if negative. Adding the independently forced qf reports outside C and comparing with zero gives the claimed lower bound. No assumptions were made on other new-new bits.

## Attain the bound

Use the canonical site pattern on every pair. There are no active triangles with three new labels. For each c in C, choose a bipartite subgraph of the a-by-b new cross pairs of maximum degree q with min(ab,qa) edges. Such a graph exists: if b≤q take the whole rectangle; otherwise give each of the a left vertices q successive cyclic right addresses, starting at successive multiples of q, so the right degree is at most ceil(aq/b)≤q. Omit the triangle through c precisely on this subgraph. All new-old pair budgets are respected by the degree cap, and each new-new pair is used at most once for each of the q old c, so its budget is respected too. All other active new reports remain. Thus the exact overflow is q times the bipartite edge deficit, and altering arc bits cannot lower it. The calculation is a finite switching result, not a number-theory conclusion.
