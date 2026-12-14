# The five-cycle behind a prime-wheel cooling certificate for Gilbreath

Use half-gaps \(g_i=(p_{i+1}-p_i)/2\) of an odd-prime word. For any positive integer tape \(g\), define \(Dg_i=|g_i-g_{i+1}|\). A word is **wheel-admissible modulo \(W\)** if \(a+2\sum_{j<i}g_j\) is a unit mod \(W\) at each vertex, including both ends. Any actual consecutive prime block strictly above the largest prime in the wheel passes this condition; the converse is not used. Caps refer to the *entire* input cone. The point is a certified handoff to lower-height comparison, not an assumption that prime gaps are bounded.

## A literal five-cycle of possible top-height ancestry

At cap four, modulo three rules out any consecutive \(1,4\) or \(4,1\): their two nonzero steps agree mod three and would hit zero. Thus the first difference row is already capped at two.

At cap five, first differences are in \(\{0,1,2,4\}\): difference three would use adjacent \(1,4\) or \(2,5\), again two same-sign nonzero steps mod three. Also \(4\) and \(0\) cannot be adjacent in that row. A difference four comes from \(1,5\); an adjacent zero would repeat the neighboring gap \(1\) or \(5\), forbidden for the same reason. Therefore the second row is capped at three.

Now suppose a later apex has height three. Apply the [maximum-symbol ancestry lemma](https://github.com/eliottcassidy2000/abstract-structures/commit/90ad63ed54a83c21fe30e900de4178decedf39a8) to its second-row ancestry: that entire interval must be in \(\{0,3\}\) and contain a \(3\). A \(3\) can only come from a first-row \(1,4\) pair. Along such an interval the first-row values must stay in \(\{1,4\}\), because an allowed transition preserves its value or swaps \(1\) and \(4\). Thus the *positive top gaps* march along
\[
1\!-\!2\!-\!3\!-\!4\!-\!5\!-\!1.
\]
The wrap is difference four; the other four edges are difference one. This is a literal degree-two Moore five-cycle in the marked ancestry of a height-three contact, not just a correspondence of numbers.

## Exact prime-wheel expiry bounds

The following are sharp for their wheel model. Heights shown in the last column cannot occur at **any** greater depth, provided the entire input cone obeys the cap and wheel.

| Top cap | Odd wheel \(W\) | Height | Last possible depth |
|---:|---:|---:|---:|
| 5 | \(3\cdot5\cdot11=165\) | 3 | 63 |
| 5 | \(3\cdot7\cdot11=231\) | 3 | 79 |
| 5 | \(3\cdot5\cdot7\cdot11=1155\) | 3 | **40** |
| 6 | \(1155\) | 4 | **32** |
| 6 | \(1155\cdot13=15015\) | 4 | **28** |

For cap five, the five-cycle lifted over the residues modulo \(1155\) has 855 states and is acyclic. Its longest path has 41 gap letters. The next section gives the exact Pascal test and witnesses, including when the coarser path-length bound is not sharp. In contrast mod \(3\cdot5\cdot7=105\) does **not** bound height-three depth even on positive cap-five tapes. The cyclic gap word
\[
(5,1,5,4,5,1,5,4,5,4,5,4,3,2,3,4,5,4,5,4,3,2,3,4,5,4,5,1)
\]
starting at residue \(1\) returns to that residue and always stays in units of \(105\). The first row is \(1+3b_i\), where \(b_i\) is the indicator of a wrap edge. This binary word has minimum period 28. It cannot vanish in the binary difference evolution: extinction after \(d\) steps would imply \((1+S)^{2^j}b=0\) for some \(2^j\ge d\), hence \(S^{2^j}b=b\), contradicting its minimal period. Thus positive cap-five blocks passing the three-prime wheel can have height three arbitrarily late. This is a synthetic wheel trace, not an actual prime counterexample.

For cap six the first row is capped at five. A height five at depth three or later would require an all-\(\{0,5\}\) first-row cone containing a five. Its top word must stay in \(\{1,6\}\). Both gaps are \(1\bmod5\), so four consecutive such gaps hit a multiple of five among their five vertices. Therefore at depth three, and afterwards, the cap is four. For the height-four maximum argument use the *third* row as the capped row. This gives the last two entries of the table.

## Finite certificate, including exact parity

After an analytically proved depth \(d\) and cap \(H\), make a vertex from a unit residue and a length-\((d+1)\) top-gap word whose depth-\(d\) apex is \(0\) or \(H\). A directed edge shifts that word one gap right, retaining exact overlap and updating the residue by twice the removed gap. Keep only vertices that can reach or can be reached from a vertex whose apex is \(H\). Any all-\(\{0,H\}\) strip that can still contribute \(H\) lies in that graph. A directed path of \(l\) vertices gives an apex at depth \(d+l-1\). Since the strip is \(H\) times a binary word, it yields \(H\) iff the XOR of the vertex bits at positions \(j\subseteq l-1\) is one. A two-bit backwards DP records possible parity along paths of each length, with the Lucas mask fixed for that length. It yields a witness by backtracking and the value is checked by literal absolute differences.

For the five table rows the maximum retained path lengths are \(63,79,39,32,26\), respectively. The maximum **successful** lengths are \(62,78,39,30,26\). In particular the cap-six bound for \(W=1155\) uses an actual sign-sensitive row read: a path-length estimate alone would leave two extra levels. The replay checks acyclicity, the parity optima, and reconstructs all witnesses.

[Runnable exact certificate and finite prime replay](https://github.com/eliottcassidy2000/math/blob/d9eb31563fdec963266fbbb5f5bd59d21417a140/04-computation/gilbreath_cap_five_six_wheel_replay_20261214.js). On actual primes through two million, restricting each apex to a cone with the corresponding cap, the last heights three for cap five and four for cap six appear much sooner, at depths 10 and 8. The longest input cap-five and cap-six runs found have 28 and 37 gaps respectively. These are finite measurements, not substitutes for the proven wheel bounds.

## How this enters, and does not enter, the boundary proof

After a certified depth 41 in a cap-five cone, further work needs only the cap-two geometry: an apex at height two requires the whole corresponding depth-41 subcone to be even and its scaled Pascal XOR to be one. A single odd witness anywhere in that subcone destroys the last orange contact. Thus the cap-five computation reduces the **full integer** boundary test to one parity shelf, without asking that the raw half-gaps stay binary. For a cap-six cone the exact wheel certificate hands off to cap three at depth 33 (or 29 with prime 13); a new argument is still needed for its remaining height-three contacts.

The actual Gilbreath problem is at the marked prime \(2\), not at an arbitrary place in a wheel. The initial leftmost difference is one and the other entries are even. At any later step that first coordinate stays one exactly when the adjacent even entry is \(0\) or \(2\), assuming the previous first coordinate was one. Therefore a proof still has to control cones reaching the boundary at \(3\), including top gaps larger than the caps here and the finitely many initial wheel exceptions. One cannot paste the cap-five certificate across a large gap or invoke an infinite bounded-gap wheel tape. This gives an exact local obstruction and a specific smaller boundary task, not a proof of Gilbreath.

**Archive draws.** [Odd-cycle Marcus occupations](https://github.com/eliottcassidy2000/math/commit/999dd61f628e515fc47257cc5325783a6a445c67) separate a true occupation cycle from a numerical cut count; here the physical gap alphabet is the five-cycle. [The induced knight staircase](https://github.com/eliottcassidy2000/math/commit/9fc108afe099fb6f0bd3f5e4c922895a8a6b60f0) keeps the allowed directions when transforming cone coordinates, as the wheel lift must do here. [The rooted Fibonacci inventory](https://github.com/eliottcassidy2000/math/commit/2af638784ce6e6b1ae89fc0879a2a035ee7a6788) counts classes only after retaining a mark; here the starting residue is precisely the mark lost by the bare five-cycle.
