# The three matchings recover the four-letter chain

**PROVED, with a seven-site calculation.** Take two ordinary boards $P\to w\to Q$ with $P\to Q$, each with its own fixed ends. The word $w$ is a transitive chain of $n\ge7$ sites. Give two apices $a,b$ arbitrary fixed contacts to the ends, either direction between them, and independent letters $2u_i+v_i$ on the chain, recording their wins. Allow any permutation of the $n$ sites and **any separate permutation of the four letters at every site** between the boards. Denote this change of variables by $\phi$.

Suppose for every word
$$
                 H'(\phi w)=\lambda H(w)+c,\qquad\lambda\ne0.        \tag{1}
$$
Here $H$ counts directed Hamilton paths and the constants are real. Then

1. $\lambda=H(P')H(Q')/(H(P)H(Q))$. The site order is the original order or its reversal.
2. After possibly taking the converse of the entire second board and renaming its apices, the letters agree site by site. Four normalized endpoint counts below must agree too.
3. If all ends are transitive, $\lambda=1$ and $c=0$. Only sources, sinks and the stated symmetries are invisible.

This rules out a universal $+2$ or an affine doubling in that class, even with frames chosen anew for each width. A Latin square row acting on one site is allowed. Dependence of that row on another free site is outside (1). Compare the [fixed-frame estimates](chan-pak-two-apex-prefix-transport.md) and the [binary construction obtained by changing the distinguished vertex](chan-pak-remarking-23-and-seven.md).

## A tetrahedron and the three matchings of four sites

A letter gives three balanced signs $X=(-1)^u,\ Y=(-1)^v,\ Z=XY$. The four triples are the vertices of a regular tetrahedron since the squared norm is three and distinct dot products are $-1$. A permutation acts on its three axes up to sign. In fact the six balanced signs are just $\pm X,\pm Y,\pm Z$. The contact tensor will distinguish a plane inside this three-dimensional space.

At four sites $i<j<k<l$ take the part of $H$ centered separately in each of those four arguments, by subtracting its average in that argument. A path tests at most two contacts at each apex. Hence the part surviving all four centerings has one factor per site, two of type $u$ and two of type $v$, and no dependence on other letters. Incoming tests each supply one minus sign. All ordinary vertices of $P$ must occur before the first apex and those of $Q$ after the last. Put $h=H(P)H(Q)$ with $H(\varnothing)=1$.

Write $A=j-i,\ B=k-j,\ C=l-k$ and
$$
 a_0=2^{A-1},\qquad b_0=3^{B-1},\qquad c_0=2^{C-1},\qquad x=[A=1],\quad z=[C=1].
$$
In the sign basis divide out $h/16$. Each row pattern and its complement have equal coefficients. The three matchings give
$$
 \begin{array}{c|c|l}
 \text{pattern}&\text{pairs}&\text{coefficient}\\\hline
 uuvv&12,34&D=(a_0+x)(c_0+z)\\
 uvuv&13,24&R=2a_0b_0c_0+xc_0+a_0z\\
 uvvu&14,23&N=2a_0c_0(1+b_0).
 \end{array}                                                        \tag{2}
$$
To count them for one apex order, let $X_0$ close gap zero, $I$ open gap one, $Y_0$ close gap one and $J$ open gap two. Permute these four endpoints in chain order subject to $I$ before $Y_0$. In each intervening interval the number of available gaps is one plus the number of openings minus the number of closings so far. Before and after the four endpoints there is just one choice. Grouping the twelve orders by matching gives these triples of available counts, including multiplicities.

| matching | triples |
|---|---|
| $D$ | 212, 210, 012, 010 |
| $R$ | 232, 232, 210, 012 |
| $N$ | 232, 232, 212, 212 |

Raise the entries to $A-1,B-1,C-1$ respectively, using $0^0=1$. The other apex order complements each pattern, so the table counts each specified pattern exactly once per listed order.

**A signed cancellation.** With the Pfaffian signs of the [four-vertex tournament calculation](rule90-four-vertex-tournament-mixed-bit-pfaffian_20261215.md), the combination is
$$
                     D-R+N=3a_0c_0+xz .
$$
It deletes the entire central ternary scale. These are path weights on the three perfect matchings, with the signs inherited from the increasing order. No pairwise outcome was inferred from a tie. The connection keeps the signs but the signed sum loses $B$. In particular a single Pfaffian cannot decide whether the four sites are consecutive.

There is a second ambiguity. For any fixed $B$, even **all three** readings agree for $(2,B,4)$ and $(3,B,3)$. Only the sum $A+C$ remains when $A,C>1$. This is the same loss of shape as retaining area in a [Mondrian rectangle calculation](mondrian-crossing-split-local-inverses-and-sharp-branch-count.md). The information to restore is incidence with adjacent windows. Compare the [square-sum bicliques](../05-knowledge/results/session57_square_sum_magic_paths_20261025/integer-bicliques/REPORT.md) where a magic square of squares needs the additional parallelogram equalities. Squaring the three readings here would still fail on the same two gap triples.

## Recovering the chain

At any one site the tensor in (2), flattened against the other three, has exactly the span of $X,Y$ there. Both types occur and their coefficients on the other three sites have disjoint supports. So the letter permutations preserve that plane. They can only swap the two rows and change their signs. The swaps must be common to all sites. On any quadruple a proper nonempty subset of swaps takes some two-two assignment out of the six allowed assignments. Taking overlapping quadruples proves the assertion. This uses compatibility across the full word, in the spirit of the [two Latin square gluing test](oca-tournament-quadratic-joint-gluing-latin-trades.md).

All six coefficients are positive on every quadruple. Thus the product of the four signs on a balanced assignment is the same sign on every such assignment. Replacing one of its sites while retaining the other three shows that the sign for each row is constant across all sites. Therefore the product is positive.

The minimum, over all quadruples, of the largest entry in (2) equals four. It is attained exactly on consecutive windows of length four, since $N>4$ otherwise. This forces the scale $\lambda$ in the theorem and preserves those windows as sets. Two windows meet in three sites precisely when they are adjacent in the path of windows. A permutation of that path can only preserve or reverse its order. For $n\ge7$ the list of windows containing a site distinguishes every site. This proves the order assertion. Reverse all arcs of the second board if needed, reversing each directed path and complementing both rows. Rename the apices to remove the common swap. Only independent whole-row complements remain.

## The remaining signs and the boundary

For a fixed exterior $P$, write $V(P)$ for the number of ordered splits into two directed paths whose second path begins at a vertex beaten by $b$, divided by $H(P)$. The first path can be empty. Write $V(Q^*)$ for the same expression on the converse of the right frame, complementing contacts. Use $U$ for apex $a$. On a transitive frame these are ordinary binary values, most significant bit first in the indicated direction. The first vertex of the second path determines the weight of its bit.

Keep seven consecutive sites free, absorbing all others with fixed letters into the ends. The product $h$ is unchanged since the absorbed parts are transitive and all cross arcs go forward. Use local positions 2,4,6. In turn vary the indicated single bits $uuv$ and $vuu$ by ordinary mixed differences (value at one minus value at zero). Set every other $v$ bit on the seven sites to $t\in\{0,1\}$. The other $u$ bits do not matter. The column of differences is
$$
 h\begin{pmatrix}32&-4\\4&-32\end{pmatrix}
   \binom{V(P)+t}{V(Q^*)+1-t}.                                  \tag{3}
$$

Here the symbols for the ends include absorbed sites. To justify (3), the two $a$ tests leave at most one further $b$ test beyond the selected one. In particular the apex edge cannot be used. If no further exterior contact is used, first set the left contacts to losses and the right to wins for both apices. Such ends are initial and final blocks contributing the factor $h$. A changed exterior bit contributes only via four contacts. A selected left exterior vertex must open a path, since closing the initial gap there would leave site 1 without a gap. Its side then contributes exactly a split counted by $H(P)V(P)$, with the remaining possibilities identical to one marked extra site just before the seven. The other end contributes $H(Q)$. The right contribution is the reversed test. This proves the reduction to one-site probes even for nontransitive ends.

For completeness the differences at $t=0,1$ with no ends are $(-4,-32),(32,4)$. Adding one left win of $b$ adds $(32,4)$ to either pair. Adding a right loss adds $(-4,-32)$. These finite numbers follow by assigning each site to one of three ordered gaps, sorting within gaps, and summing valid assignments with sign $(-1)^{3-\text{number of selected ones}}$. The [checker](../04-computation/experiments/chan_pak_contact_tetrahedron.py) performs these calculations.

The matrix in (3) is invertible. Complementing $v$ negates both mixed differences and takes $t=0$ to $1$. After normalizing by $h$ the first coordinate would require $V(P)=-(V(P')+1)$, impossible by nonnegativity. Exchange the two rows to exclude the other complement. Use the first seven positions to read the original left endpoint counts and the last seven to read the original right ones. This proves the second assertion.

For transitive ends, the two left binary readings recover every letter up to initial zeros, the right readings up to terminal threes. These are disposable sources and sinks. If the apex edge alone differs, the mixed coefficient at $u_i v_j$ for free sites $j\ge i+2$ in $H_+-H_-$ is $2^{j-i-1}$ by [the adjacent-apex formula (3)](chan-pak-four-letter-quotients.md#the-exact-dyadic-response-and-the-splice-correction). Equivalently, place the two apices consecutively and choose the gap for each site strictly between the two tests. This rules out a constant difference. Thus (1) is trivial for transitive ends.

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/chan_pak_contact_tetrahedron.py`. In addition to the probes, it checks (2) on all 64 gap triples with entries one through four, and (3) by direct path DP with a directed triangle at either end.

**OPEN.** Arbitrary nontransitive ends can have the same four normalized readings and different heights. The [Paley interior switch](chan-pak-paley-interior.md) gives a constant translation of 144. The theorem does not classify such ends, nor words chosen separately after seeing the target.
