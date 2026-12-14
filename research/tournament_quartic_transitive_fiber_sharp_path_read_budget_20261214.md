# On the extremal mod-four quartic fiber, path counts need the full bit budget

Use the transitive labeled reference 0→1→⋯→n−1 (all forward arcs). A cut-switch is given by bits u_i, u₀=0, reversing exactly the arcs with distinct endpoint bits. The path report is the vector of directed Hamilton-path counts of every labeled induced subtournament.

## An inversion in the binary word makes the entire switch visible

For i<j<k, the triple is cyclic exactly when u_i=u_k≠u_j. Thus the empty cyclic report consists exactly of the n threshold words 0…01…1 beginning in 0. Their path reports are identical: they are all transitive. Every other switch word is uniquely recovered from its path report. In fact the triple count reads its cyclic bit (3 versus 1). Choose a cyclic triple i<j<k, and initially assign its endpoint bits 0 and middle bit 1, up to a common complement. For t<i probe (t,i,j), for i<t<k other than j probe (i,t,k), and for t>k probe (j,k,t). In each case the flag determines the missing bit relative to the known bits. Finally normalize u₀=0. This proves the assertion using only the size-three entries of the path report; it does not assume the larger counts are independently supplied. In the full transitive switch class there are exactly 2^(n−1)−n+1 distinct path reports.

## Exact count and cost in the quartic fiber

Take n=4m+2. Start from [Shannon's mod-four sheet equation](https://github.com/eliottcassidy2000/abstract-structures/commit/19dbe5ff5e5e56538edd422ecd83d6f361395112). The fiber of the transitive reference consists of switches of parity s=Σu_i satisfying (L+sI)u constant over F₂, with L=A+diag(A1) and (A1)_i=1+i modulo 2. Subtracting successive equations is exactly
  (1+i+s)(u_i+u_{i+1})=0.
On s=0 the equal pairs are (0,1),(2,3),…,(n−2,n−1); on s=1 they are (1,2),(3,4),…,(n−3,n−2), and the last bit is 1 because u₀=0 and the parity is odd. Each sheet has 2^(n/2−1) words. All n threshold words occur, since their single change has the right parity for the sheet. So there are exactly
  2^(n/2) − n + 1
different path reports in the full quartic fiber. Once the sheet is known there are 2^(n/2−1)−n/2+1 different reports in it.

For n≥10 each of those counts exceeds half the size of its underlying orientation fiber. The information bound therefore requires n/2 binary reads on the combined fiber and n/2−1 on a known sheet, even if the questions are adaptive and not limited to arcs. They are attained by anchored arcs: read u₂,u₄,…,u_{n−2}, and additionally u_{n−1} if the sheet is unknown. In particular the sheet is read by an ordinary arc, not a separately granted parity oracle. Compressing to the path invariant does save states, but it saves **no worst-case binary read** at these sizes. This is sharp on this particular extremal family; it does not classify every mod-four contrast table.

## Six vertices: exactly one bit saved adaptively

At n=6 there are eight orientations but only three path reports. The two nontransitive words are 001100 and 011001. Read the anchored bit u₃. If it is 1, read u₄; response 0 singles out 001100. If u₃=0, read u₁; response 1 singles out 011001. Otherwise the report is transitive. Two adaptive reads are optimal.

Two fixed arc reads cannot suffice, even using unanchored arcs. On the six threshold words an arc (i,j) changes relative to the reference exactly when the threshold lies in the nonempty cut interval (i,j]. Two distinct arcs correspond to distinct nonempty intervals; each is a proper subset of the six cuts. There are at least three different response pairs on thresholds, hence at most one of the four pairs remains available for the two separate nontransitive reports. Repeating an arc supplies only one bit. Three fixed anchored reads do recover the full board by the rule above.

Direct enumeration of the quartic contrasts K_ij=d_i−d_j−(A_ij−A_ji) gave (fiber size, path-report count) = (8,3), (32,23), (128,115) at n=6,10,14. The classification and the budget are all-order proofs, not inferred from these checks.

## Archive cross-links

The [cycle-support and contact-word atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-cycle-support-and-fixed-newcomers.md) distinguishes orientation from path totals, and [the Gilbreath five-state chart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-five-tilings-and-prime-first-row-screen.md) makes the same distinction for a finite move graph versus arithmetic output. Three independent archive draws: [sorting-network exploration](https://github.com/eliottcassidy2000/math/commit/5f63f488f0c96c8932ceb3fb20695bc9c4d7de90) suggests threshold witnesses for the difference between a fixed batch and a branch; [Moore tower three-boundary gluing](https://github.com/eliottcassidy2000/math/commit/46039ff0c2cae2b71ea7704a3eded6ed916b79e7) suggests testing all sides of a marked triple before claiming reconstructibility; [cactus parity-join repair](https://github.com/eliottcassidy2000/math/commit/e0845e484d88cc7f78d45af778f01a1398c67b6a) separates the cost of selecting a sheet from the cost of reading within it. No transfer to prime-height arrays is established by these analogies.
