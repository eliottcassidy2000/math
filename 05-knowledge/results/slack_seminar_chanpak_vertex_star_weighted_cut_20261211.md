# An entire Chan–Pak vertex star is one nonnegative directed cut

December 11, 2026. [Weil's intercomponent flip identity](weil_tournament_every_intercomponent_flip_endpoint_formula_20261211.md) and [the endpoint-star discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796952763530449) count single reversals. The full star has interference: starting with a source, flipping one edge can help while flipping the whole star makes it a sink and loses all the gain. There is nevertheless an exact nonnegative representation for every star at once.

Let \(B\) be a nonempty tournament, \(H(B)\) its Hamilton-path count. For \(a\ne b\), let \(P(a,b)\) count ordered decompositions of \(B\) into two nonempty complementary directed paths, the first ending at \(a\) and the second starting at \(b\). Put weight \(w_{ab}=P(a,b)+P(b,a)\) on the unique oriented arc \(a\to b\). Adjoin \(x\) with \(a\to x\) for \(a\in S\) and \(x\to b\) for \(b\notin S\). Then
\[
                    H(B+x)-H(B)
             =\sum_{a\notin S,\ b\in S,\ a\to b}w_{ab}.
\]
The zero cuts are exactly the prefixes of the strong-component order of \(B\), including the empty and full prefixes. In particular every mixed star on a strong \(B\) increases \(H\) strictly, and gives a strong tournament. The gain after arbitrary simultaneous star edits is a directed cut, not a sum of the single-edge gains.

**Proof.** Start from each Hamilton path of \(B\). Scan the membership bits along its vertices (1 for \(S\)), putting a virtual 1 at the left and 0 at the right. Insertion is possible precisely at \(1\to0\) transitions. Their number equals one plus the number of \(0\to1\) transitions. A \(0\to1\) transition on \(a\to b\) occurs in exactly \(P(a,b)\) full paths, by cutting the old path at that arc. This counts all new paths for which deletion of \(x\) leaves a Hamilton path. A new path not counted has \(b\to x\to a\) with \(a\to b\) in \(B\); deleting \(x\) leaves two directed paths with a broken join. Their number is exactly \(P(b,a)\) for that same crossing. These sets of paths are disjoint, which proves the formula.

Within each nonsingleton strong component, choose a Hamilton cycle and extend any of its arcs to a spanning path of that component by breaking a different arc. Include the other components in forward order. Thus the positive-weight support contains a spanning directed cycle there; a nonconstant cut in that component has a strictly positive crossing. Also a full Hamilton path of \(B\) provides one positive bridge between each pair of adjacent components. If every component is constant in membership, a nonprefix cut contains an adjacent \(0\to1\) bridge, so it is positive too. Conversely a prefix has no forward crossing in the specified direction.

Write \(J=\sum_{U\subseteq B}H(B[U])H(B[B\setminus U])\) with empty count one. The sum of all arc weights is \(J-2H(B)\) by counting each ordered nonempty cover once. Complementing \(S\) gives the opposite directed cut, so the sum of the two gains is exactly the *undirected* weighted cut; any individual gain equals half that cut plus half the signed vertex imbalance across it. Independently fair star bits give mean \(H(B)+(J-2H(B))/4\) and some star attains at least the mean. For a strong \(B\) with at least three vertices a maximizing star is mixed. This is a reduction of the prescribed-count problem to directed weighted cut values with completely specified weights, not a claim of cofinite realizability.

## Transitive control: a sharp maximum at each star degree

If \(B\) is transitive on \(1,\ldots,m\), with \(i\to j\) for \(i<j\), the weights are explicitly
\[
                 w_{ij}=2^{j-i-1}+\mathbf1_{\{j=i+1\}} .
\]
For \(P(j,i)\), all vertices below \(i\) must go to the first path and all above \(j\) to the second, while the strictly intermediate vertices can go to either. For \(P(i,j)\), joining the paths would have consecutive vertices \(i,j\) in the unique full path, so it is the indicated adjacent bit.

Fix \(|S|=m-k\), \(1\le k<m\). Swapping any adjacent membership bits \(10\) to \(01\) increases the cut strictly. The pair itself adds the adjacent weight 2, and any crossing from a 0 earlier or to a 1 later keeps its endpoints or replaces its span by a larger one, with nondecreasing weight. Thus the unique maximum is the word \(0^k1^{m-k}\). Summing its crossing weights gives
\[
                 H_{\max}=2^m-2^k-2^{m-k}+3 .
\]
In particular the unrestricted maximum is at the two central star degrees (one if \(m\) is even). This control is on top of a transitive base; it is not a maximum theorem for unrestricted strong tournaments.