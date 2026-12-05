# The three-node four-vertex atom and a single-arc 23-anchored fork

## In the merged metagraph, the atom is 8 tilings on 3 nodes

Pin the Hamiltonian order \(0\to1\to2\to3\), writing bits in chord order \(02,13,03\). Keep all eight tilings as distinct states, but merge isomorphism classes with their converses in the metagraph. The node loads are then **1, 2, 5**:

| merged node | tilings |
|---|---|
| transitive | 000 |
| triangle with a source or sink | 010, 100 |
| strong | 001, 011, 101, 110, 111 |

The axis involution exchanges the first two bits, and the line involution complements all three. Thus the blue lines are \(000\leftrightarrow111\) (between nodes) and \(001\leftrightarrow110\) (a loop on the strong node). The two black lines \(010\leftrightarrow101\) and \(100\leftrightarrow011\) are parallel between the middle and strong nodes. These colored metagraph lines are distinct from the ordinary one-arc adjacency on tilings. The two middle tilings have the same unrooted count, 3, but the source and sink retain different roles when a further vertex is attached. The [tetrahedral XOR coordinates](../tournament_fractal_xor_atoms_20261205/README.md) describe the eight states before this compression; do not substitute them for the three-node quotient.

## A single ordinary arc realizes the offset

Orient the five core vertices forward except for the backward arc on pair \(04\), and compare this with the board also reversed at \(02\). In each board one apex beats exactly core sites 0 and 3. Put \(a=H(S)\), let \(B\) be the weighted count of before/after allocations ending just before the apex at a vertex that beats it, and let \(h=H(S+v)\), as in the [previous suffix interface](../chanpak_reciprocity_pentagon_gate_20261205/README.md).

| core backward pairs | \(a\) | \(B\) | \(h\) | cyclic triples |
|---|---:|---:|---:|---|
| \(02,04\) | 9 | 41 | 23 | 012,014,034 |
| \(04\) | 9 | 41 | 25 | 014,024,034 |

So reversing \(02\) gives an exact **+2** offset while preserving both channels, for every transitive prefix ending in comparison bit 0, with all prefix-to-core arcs forward. It moves the cyclic triangle from \(012\) to \(024\); it does not rely on a cyclically invisible module flip. In the unmarked five-core the shifted triangle does not change the total: both cores have three directed triangles and one directed pentagon. Their path counts agree by the [odd-cycle formula](https://arxiv.org/abs/2307.05569). After the apex is marked, the offsets differ.

The finite rooted-interface census uses all \(2^{\binom n2}\) core boards, all unordered adjacent pairs of boards, and all \(2^n\) apex masks. At core order four, 432 comparisons preserve \(a,B\), none change \(h\). At order five, 12,160 preserve \(a,B\), and 360 of these change \(h\). The latter split into three lots of 120 by \((a,B,|\Delta h|)\): \((9,41,2),(9,9,2),(9,66,6)\). Here a pair of core boards is counted once for each apex mask. Appending a singleton that loses to the entire old board and the apex preserves the three quantities, so the order-four census also excludes a smaller mechanism of this type.

## Fit into one exact 23-anchored family

Take the word \(P0^kU_{\rm head}1^{t-8}U_{\rm tail}0^\ell W\), with \(k,\ell\ge1,t\ge9\). A comparison bit 1 means the apex beats the site. All arcs between the ordered core sites go forward except the listed backward pairs in the final suffix \(W\). Suffix positions start at 0.

| role | prefix \(P\) | head | tail | suffix \(W\) | backward pairs in suffix |
|---|---|---|---|---|---|
| center | 0100111010110010111 | 01101000 | 10010111 | 011010000110 | \((5,7),(5,9)\) |
| lower | 1000110110101000011 | 10111100 | 01000011 | 101101010010 | \((7,9),(7,11)\) |
| upper | same | same | same | same | \((7,11)\) |

Direct subset DP on the suffix-plus-apex gives \((a,B,h)=(9,7185,2981),(9,5986,4253),(9,5986,4255)\). The lower/upper suffixes prepend seven comparison sites before the five-core of the local witness. An ordered transitive block followed by a fixed suffix combines via the ordered-block rule in the previous proof.

For the full computation put \(X=2^k,Y=2^\ell,L=t+8,M=2^t-1\). Let \(z\) be the prefix value, \(u\) the middle value, \(r\) its reversal, and \(F(q)=H(\mathrm{bin}(q))-q+(q\bmod2)\) the transitive-word correction. The common formula is
\[
 H=(a+B)(z2^LXY+uY)+a(-zrX+F(z)+F(u)-2)+h.
\]
The center and target values are \(z=4605(35,63)\), \(u=M(105,189)\), \(r=M(234,195)\), and \(a+B=(7194,5995)=1199(6,5)\). The three growing coefficients are exactly in ratio \(2:3\). The two prefix \(F(z)\) values are \(-147119,-220655\). Writing \(Z=2^{t-8}\), the middle \(F(u)\) values are \(-24570Z+195,-36855Z+291\). The remaining exact identities are
\[
2H_{\rm lower}-3H_0=9\cdot46+2\cdot4253-3\cdot2981=-23,\qquad H_{\rm upper}-H_{\rm lower}=2.
\]
Oddness implies \(m=(H_0-23)/4\) is integral, giving the two target heights \(23+6m,25+6m\). At \(k=\ell=1,t=9\) the counts are
\[
607\,562\,107\,886\,027\ \longrightarrow\
911\,343\,161\,829\,029,\quad 911\,343\,161\,829\,031 .
\]
The upper and lower targets differ by **one arc**, so the earlier four-reversal dip/overshoot between the two targets is gone. The center and lower endpoints live on one roster and differ by 27 arcs. No monotonicity or cap for that part is needed for endpoint existence.

## What is still missing for Chan–Pak

The step \(H\mapsto H+2\) is certified for this family, but its starting height is not prescribed. With the displayed fixed cores and prefixes, the three run parameters give only \(O((\log N)^3)\) heights up to \(N\), by the positive growing coefficients at the permitted base point. Thus these boards by themselves cannot cover all odd heights, much less supply the two induction branches at each \(m\). The improvement is structural: the two branches can use the same exact board up to a single arc, so from now on the main target can be phrased as **placing a board with a marked, transmission-preserving arc at the required lower height**, rather than finding an independent second board.


## The marked +2 starts have no congruence obstruction

This statement uses the five-core \((a,B,h)=(9,41,23)\) with an arbitrary transitive comparison prefix \(A\) ending in 0, not the more restrictive 23-anchored pair of slopes. For **every** modulus \(M\), every residue compatible with an odd height is the starting height of infinitely many such one-arc +2 gates. In particular the obstruction to prescribing the lower height of this gate is not a fixed residue exclusion.

Write \(M=2^e m_o\) with \(m_o\) odd. Choose \(r\ge\max(1,e)\) a multiple of the order of \(2\) modulo \(m_o\) (use 1 when \(m_o=1\)). Repeat the transitive comparison block \(1^r0^r\) before a fixed final comparison tail. After each block the binary value of the entire prefix is \(0\bmod M\) and is even: appending the block adds \(2^r(2^r-1)\) to the shifted old value. In the transitive path-count scan the ones add nothing; the first zero receives an odd input and the later zeros receive even inputs. Therefore each block adds
\[
J=(2^r-1)^2+1\pmod M
\]
to the prefix path count. This is \(1\bmod m_o\) and \(2\bmod2^e\). These conclusions also hold for the first block starting with the empty word.

Append a fixed tail with even binary value \(v\). After the tail, both the change in the prefix value and the change in the scan contributions from the tail vanish modulo \(M\) when increasing the number of repeated blocks by one: the input values are congruent modulo \(M\) and have the same parity. Thus the gate starting height
\[
9[H(A+\mathrm{apex})-1]+41\,\operatorname{val}(A)+23
\]
advances by \(9J\bmod M\) for each repeat. Its period reaches exactly one class modulo \(\gcd(9J,M)=\gcd(9,M)\gcd(2,M)\). Oddness supplies the \(2\)-condition. For the remaining condition, choose \(v\) to solve \(23+41v\equiv\text{target}\pmod{\gcd(9,M)}\). An even choice always exists since 41 is prime to 3. This proves the residue statement; increasing by whole repeat periods gives unbounded heights with each residue. It does not prove that any one of these absolute heights is prime, or that the exact 23-anchored fork has the same residue flexibility.
