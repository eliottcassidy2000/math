# A sharp apex-port divisibility bound for ordinal triangle banks

This strengthens the [one-apex contact formula](./shannon_chanpak_apex_triangle_contact_sharp_gaps_20261212.md). Let \(T\) have \(a\) marked apex vertices whose deletion leaves \(k\) directed triangles ordered in an ordinal sum. There are no conditions on the directions of the apex edges. Then
\[
                   3^{\max(0,k-2a)}\mid H(T).
\]
For \(a\ge1,\ k\ge2a\), the exponent \(k-2a\) is sharp **even among strong tournaments**: examples have \(v_3(H)=k-2a\). In particular one cannot obtain consecutive odd values in this multi-apex sector when \(k\ge2a+1\).

More generally, the blocks can be arbitrary tournaments with semiregular automorphism groups of orders \(m_i\) (no nonidentity element fixes any vertex). Then the port bound is the gcd of all products of \(k-\min(k,2a)\) of those orders. A regular translation action on any odd-sized cyclic tournament gives \(m_i=|C_i|\).

## Proof by independent rotations

Use the [Grinberg–Stanley packing formula](https://arxiv.org/abs/2307.05569). Group the packing terms by their collection \(\mathcal M\) of cycles containing at least one apex. All remaining cycles lie within individual ordinary blocks, because block edges only go forward. Let \(U\) be the set of ordinary blocks used by \(\mathcal M\); let \(P\subset U\) be the blocks whose vertices are immediately before or after an apex in some cycle in \(\mathcal M\). There are at most \(2a\) such blocks.

Fix \(U,P\). For every block in \(U\setminus P\), apply its automorphism group independently to the entire packing. This preserves every used edge: inside a block it is an automorphism; between ordinary blocks the directions are uniform; and no chosen edge from a rotated block touches an apex. Every such group action preserves \(U,P\) and the packing weight. Together the groups act freely: any cycle in \(\mathcal M\) must be fixed as a cycle by a packing stabilizer because it contains a fixed apex, and a directed simple cycle with one vertex fixed is fixed pointwise. Each block in \(U\setminus P\) contains such a fixed used point, which forces its stabilizer element to be the identity by semiregularity.

Choose the ordinary cycles on residual vertices of the used blocks and include them in this action. On the untouched blocks, sum their independent native packings, yielding \(H(C_i)\) for each. This number is divisible by \(m_i\), since any automorphism group of order \(m_i\) acts freely on the set of Hamilton paths (a path lists each vertex at a specified position). Each orbit of the used-sector packing terms thus contributes a multiple of
\[
       \left(\prod_{i\in U\setminus P}m_i\right)\left(\prod_{i\notin U}m_i\right)
       = \prod_{i\notin P}m_i .
\]
This proves the gcd and the triangle formula. The same argument works for a marked subclass of packings defined by which apex–apex arcs the cycles use. In particular, if a designated apex–apex arc must be used, the port cap is \(2a-2\), not \(2a\): that one edge consumes an incidence at each of its apex endpoints.

## Strong sharpness

For one apex, use the exact one-apex formula. At \(k=2\) the shore profile \((1,2)\) gives \(H=31\). At \(k=3\) use \((2,1,2)\); at \(k\ge4\) use \((1,1,0,\ldots,0,2)\). These boards are strong by the endpoint criterion. After extracting \(3^{k-2}\), only adjacent pairs remain modulo 3, giving \(-\sum_{i<k}r_ir_{i+1}\not\equiv0\bmod3\) in these cases.

For \(a\ge2\), take \(a\) copies of the strong \(H=31\) gadget, each with two ordinary triangles and one apex. Join these gadgets ordinally, with any \(k-2a\) extra triangles between the first and last gadgets. The old count is \(31^a3^{k-2a}\). Reverse the single edge between the first and last apex so that the last beats the first. This makes the board strong: within each block everything communicates, all forward block edges are present except the designated reversal, and that edge supplies return travel from the last block to the first. Deleting all apexes still leaves the prescribed ordinal triangle bank.

No old cycle used the deleted forward edge, since it ran strictly forward between ordinal blocks. Every new packing uses the new backward apex–apex edge, so the refined port cap proves that all new contributions are divisible by \(3^{k-2a+2}\). Therefore the original exact \(3\)-valuation is unchanged.

For \(a=0\) the exact count is \(3^k\). The strong results are obstructions for prescribed marked decompositions, not assertions that general Chan–Pak tournaments admit such a decomposition.
