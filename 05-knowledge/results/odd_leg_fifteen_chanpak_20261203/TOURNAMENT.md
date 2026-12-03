# Which Hamiltonian counts can the odd leg 15 address?

Let \(H(T)\) count ordered directed spanning paths of a finite tournament. The directed triangle counts three. In the ordered join \(T\to U\), each spanning path traverses all of \(T\) before all of \(U\), so the counts multiply. Thus tripling a realized count is an actual operation on tournaments. On the Pythagorean branch write the odd leg as \(t\), with other sides \((t^2-1)/2,(t^2+1)/2\). Its successor sends \(t\) to \(t+2\).

The two known exclusions are 7 and 21. Interpreting the proposed correspondence through these two operations means asking for an odd-leg address \(f\), defined on **all** positive odd integers, such that
\[
            f(21)=9,\qquad f(3n)=f(n)+2 .
\]
These hypotheses force \(f(7)=7\). Defining the address on all targets is necessary here because it is intended to say something about a *missing* target. Exclusion of 7 and 21 is [THM-1370, H-spectrum omits 7 and 21](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md). The spectrum problem is [Chan–Pak, Conjecture 6.2, p. 17](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).

## Exact classification of the ordered addresses

**PROVED.** Suppose also that \(f\) is nondecreasing and takes values in the odd integers at least 3. For some real \(c\in[7/3,7]\), it has one of the following forms on positive odd integers:
\[
 f(n)=7+2\lfloor\log_3(n/c)\rfloor,
 \qquad
 f(n)=7+2\big(\lceil\log_3(n/c)\rceil-1\big).
\]
Use the first convention only for \(7/3<c\le7\), the second only for \(7/3\le c<7\). Both conventions can give the same address when no target hits a boundary. Conversely, every listed function satisfies the hypotheses.

**Proof.** Set \(b(n)=(f(n)-7)/2\) and extend it to the dense ordered set \(D=\{m/3^j:m>0\text{ odd},\ j\ge0\}\) by \(b(m/3^j)=b(m)-j\). The tripling law gives independence of representation. Clearing a common denominator gives monotonicity. The upper set \(U=\{x\in D:b(x)\ge0\}\) contains 7 and excludes \(7/3\), so its lower cut \(c=\inf U\) lies between them. It consists of the points of \(D\) above the cut, with equality either included or excluded. At level \(k\in\mathbb Z\) its upper set is \(3^kU\), since \(D\) is closed under multiplication and division by 3. Reading the intervals between consecutive cuts gives the two formulas and their endpoint rules. Conversely the logarithm formulas are nondecreasing, give the prescribed value at 7 and rise by two under tripling. Since \(1/7>1/9\), their value at 1 is at least 3. ∎

**PROVED.** As \(f\) ranges over these addresses, the union of its row-15 fibres is **exactly** the odd targets
\[
                    191,193,\ldots,1699.
\]
For every admissible address the values at \(189=7\cdot3^3\), \(567=7\cdot3^4\), and \(1701=7\cdot3^5\) are 13, 15, 17. This proves the outer bounds. For each odd \(189<n<1701\), choose \(c\) in the intersection of \((7/3,7)\) and \((n/243,n/81)\). The strict bounds on \(n\) make the intersection nonempty. Then \(3^4c<n<3^5c\), giving 15 in either convention. ∎

**FINITE-EXACT consequence using inherited coverage.** Every one of these 755 candidate targets is physically realized. Indeed the independently recertified prefix covers all positive odd integers through \(2^{32}-1\) except 7 and 21. Any additional hole would therefore have \(f(n)\ge43\), since \(7\cdot3^{18}=2{,}711{,}943{,}423<2^{32}-1\). Within this formalization, claiming that every extra hole has address 15 is logically equivalent to proving the whole conjecture. The very tripling orbit that fixes the normalization supplies an explicit tournament at address 15. Take the Paley tournament on \(\mathbb Z/7\), oriented by forward differences 1, 2, 4, and ordinally join it to a directed triangle. Its count is \(189\cdot3=567\). [Corrected prefix certificate](../../../session203/coverage-recertification/README.md) · [63 and the seven ray](../chanpak_63_group_actions_20261129/GROUPS.md)

**PROVED, with no monotonicity assumption.** Writing \(n=3^j m\) with \(3\nmid m\), all tripling-equivariant addresses have the form \(f(n)=g(m)+2j\), where the values of \(g\) are arbitrary odd legs subject only to \(g(7)=7\). Conversely the formula gives such an address. The least extra hole, if any, is a prime \(p\) or \(7p\) with \(p\ge5\) prime and \(p\ne7\), because all the exceptional arithmetic atoms 49, 63, 343 and the triangle occur physically. In particular the putative least hole would be a free input of \(g\). Taking \(g\equiv7\) satisfies the tripling rule and gives every such input address 7. Thus the tripling rule alone supplies no equation at the specific target a counterexample proof would need to control. [Exact ordinal atom reduction](../atomic_symmetry_descent_20261117/ATOMS.md)

## What multiplication by five *does* carry across

**PROVED.** For every ordered address above, an ordinal join with a count-five tournament moves the leg by 2 or 4. Over any block of \(r\) repeated joins, the number of four-unit moves differs from \(r(\log_3 5-1)\) by strictly less than 1. In particular both steps occur with positive limiting frequency, independently of the initial height or cut convention. A join with a count-15 tournament consequently moves the address by 4 or 6.

For the floor convention put \(x=\log_3(n/c)\), \(\alpha=\log_35-1\in(0,1)\). Since \(\log_35=1+\alpha\), the indicator of a four-unit move at step \(j\) is
\[
 \lfloor x+(j+1)\alpha\rfloor-\lfloor x+j\alpha\rfloor .
\]
Summing a block telescopes. The difference from \(r\alpha\) is the difference of two fractional parts, of magnitude less than 1. For the second convention replace floors by ceilings. Irrationality of \(\log_35\) follows from unique factorization, so this is an irrational mechanical word. The count-five join is concrete, for example the four-site tournament with rows \((2,4,9,3)\) in outgoing bit-mask notation. Its actual path count is checked below. This supplies a second tournament operation with a forced **distribution** of address steps, even though a constant step is impossible.

Two other maps illustrate the need to specify the preserved operation. Sending the odd cofactor \(s\) of the input \(7s\) to \(t=s+6\) sends 21 to 9 and 63 to 15. It intertwines \(s\mapsto s+2\) with branch succession. The Moore spectral equation \(h=(t^2+3)/4\) sends row 9 to 21 and row 15 to 57. It comes from an eigenvalue discriminant. The tournament heights 63 and 57 both occur. These maps encode different data and give different tests. [Moore spectral row and realizers](../chanpak_square_rail_moore_nested_quotients_20261203/README.md)

## A physical switch at the two figurate endpoints

**FINITE-EXACT.** At both of the rows singled out in the question, 3 and 25, the two octahedral totals themselves are the Hamiltonian counts of tournaments differing by a **single** arc. Ten of the first twelve odd-leg rows admit this single-arc synchronization. The remaining two rows have two-arc certificates below. Here the figurate indices are centered, so the tetrahedral and octahedral polynomials are \(x(x^2-1)/6\) and \(x(2x^2+1)/3\). The two endpoints of the tournament move are the two values of the latter sum in the specified figurate trade. [Three-row figurate proof](FIGURATE.md)

| Odd leg | Vertices | Smaller path count | Larger path count | Constant tetrahedral sum |
|---:|---:|---:|---:|---:|
| 3 | 11 | 31,271 | 31,273 | 7,800 |
| 5 | 19 | 583,619 | 583,621 | 145,860 |
| 9 | 24 | 19,246,859 | 19,246,861 | 4,811,580 |
| 11 | 25 | 63,982,775 | 63,982,777 | 15,995,496 |
| 13 | 29 | 174,102,291 | 174,102,293 | 43,525,300 |
| 15 | 28 | 410,576,159 | 410,576,161 | 102,643,680 |
| 19 | 31 | 1,694,683,719 | 1,694,683,721 | 423,670,360 |
| 21 | 33 | 3,088,968,035 | 3,088,968,037 | 772,241,316 |
| 23 | 31 | 5,331,108,911 | 5,331,108,913 | 1,332,776,400 |
| 25 | 32 | 8,791,389,099 | 8,791,389,101 | 2,197,846,300 |

For row 3 the ten-site deletion has outgoing bit masks \((450,36,393,739,719,469,134,258,90,487)\). Adjoin vertex 10 with outgoing mask 953 and reverse its arc with vertex 5. Subset dynamic programming counts the two physical orientations directly.

Every other witness in this table additionally has an induced marked product \(2\cdot1\). In each, a balanced pair of small kernels has equal \(H\) and equal marked two-path response, while its two ending counts differ by two. Join it to a rooted right board, sending all cross-arcs toward the right except the marked right-to-left arc. An independently marked induced subtournament on the left has exactly two starting paths at its mark. The right mark starts exactly one. A binary tail then sets the absolute height while preserving that starting count. The checker rebuilds the two full adjacency matrices at each row, reads the two marks on their small inputs and evaluates the proved transfer identity. [Marked product switch](../chanpak_marked_product_switch_20261202/ONE-ARC.md) · [Absolute-height transfer](../chanpak_absolute_entropy_27_31_33/TAIL.md)

**FINITE-EXACT.** The two remaining legs from 3 through 25 admit switches that exchange which of two sites the apex beats. Both changed arcs are incident to the apex and its outdegree stays fixed. At leg 7 the seven-vertex core has rows \((4,17,34,7,45,75,31)\), the apex mask changes from 8 to 16 and the right binary address stays 22000. The 23-vertex host moves from 4,290,831 to 4,290,833 at fixed tetrahedral total 1,072,624. At leg 17 use core \((2,24,67,21,37,15,59)\), masks \(49\to41\) and right address 1765512. The 29-vertex host moves from 869,695,451 to 869,695,453 at fixed total 217,423,404. The checker constructs the full boards with the convention of the two-flank formula, counts the changed arcs, and evaluates each height separately. Taken together this yields an upper bound of **two physical edits for all twelve rows**. The two displayed pairs each have edit distance exactly two even after arbitrary vertex relabeling. For every one of the \(\binom{23}{2}=253\) or \(\binom{29}{2}=406\) single-arc neighbors of the lower board, the multiset of records \((d^+(v),\{\!\{d^+(w):v\to w\}\!\})\) differs from that of the upper board; the checker compares them all. Each endpoint count is also recovered by an independent ordered-block dynamic program after deleting the last vertex, with the seven-site core followed by singleton blocks in tail order. Other isomorphism classes at these heights might still admit a one-arc crossing. [Two-flank formula and adjacency convention](../chanpak_gap_star_ports_20261122/replay.py)

**PROVED.** A useful source of right boards at this exact gap is a tournament \(C\) with a vertex \(i\) that starts precisely one spanning path. Adjoin \(r\) beating only \(i\). Let \(h=H(C)\), let \(E_i\) count full paths ending at \(i\), let \(R_i,R'_i\) count ordered two-path covers in which the first path starts or ends at \(i\), and let \(Z\) count all ordered two-path covers, allowing empty slots. Then
\[
 S_r(C+r)=1,\qquad H(C+r)=h-E_i+R_i,\qquad R'_r(C+r)=Z-R'_i.
\]
A spanning path either ends at \(r\) after a vertex other than \(i\), or leaves \(r\) for \(i\). In the second case its two pieces in \(C\) give exactly the \(R_i\) covers, including the possible empty prefix. Deleting \(r\) from its marked final slot in a two-path cover leaves any cover except those whose chosen slot already ends at \(i\). This explains all three identities. The unique-start recursion makes the input family enumerable without generating all tournaments of a given order. At leg 25, a ten-vertex \(C\) and a binary tail of length 15 suffice. [Rooted Fibonacci recursion](../chanpak_e31_physical_20261122/README.md) · [Literal witnesses and verifier](leg_address_check.py)

## Reproduction

From this directory run `python3 -B leg_address_check.py`. It constructs the full range union using rational cuts, checks the two endpoint conventions by integer comparison, verifies the tripling orbit against literal tournaments, and checks every window in a finite five-join control. The prefix certificate and the global exclusion theorem are inherited. The classification quantifies over all real cuts by the proof above.
