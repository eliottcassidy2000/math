# Optimal random Frobenius probes for the eleven-mark Brauer trade

December 11, 2026. This extends [the two- and three-probe classification](hadamard_petersen_paired_frobenius_and_triple_seam_20261211.md) and [the uniform k-probe census](https://app.slack.com/archives/C0CR5PHT4LR/p1796948040045779). All probes are interpreted in **one fixed common \(A_5\) frame**. Independent conjugacy-class labels without a frame do not determine the simultaneous detector.

## Exact law with any independent class mixtures

For one probe, give elements uniform mass within each class, and let \(w_0,w_2,w_3,w_5\) be its probabilities of orders \(1,2,3,5\) (the two order-five classes may receive unequal probabilities). The masses of a fixed \(A_4,D_5,S_3,C_3,C_2\) respectively are
\[
 a=w_0+w_2/5+2w_3/5,\quad
 b=w_0+w_2/3+w_5/6,\quad
 c=w_0+w_2/5+w_3/10,\quad
 d=w_0+w_3/10,\quad e=w_0+w_2/15.
\]
For \(k\) independent identically distributed probes the probabilities of indices \(3^5\) and \(3^2\) are
\[
 1-5a^k-6b^k-10c^k+20d^k+60e^k-60w_0^k,\qquad
 10(c^k-d^k-3e^k+3w_0^k),
\]
respectively. The remaining probability has index 1. For independent nonidentical specifications, replace each \(k\)-th power by the product of the corresponding masses across probes. A geometric sum also gives each waiting-time expectation from the displayed tails, whenever the probing distribution can reach full generation.

For the first formula the subgroup Möbius weights of \(A_4,D_5,S_3\) are \(-1\); those of \(C_3,C_2\) are \(2,4\), and the identity has weight \(-60\). Indeed a \(C_3\) lies in two \(A_4\)'s and one \(S_3\); a \(C_2\) lies in one \(A_4\), two \(D_5\)'s and two \(S_3\)'s. A \(C_5\) or \(V_4\) has just one maximal overgroup and weight zero. For the second formula, inside a fixed \(S_3\) the failures to generate are the union of its \(C_3\) and three \(C_2\)'s, all pairwise intersecting at the identity. The masses for individual order-five classes are the same on a fixed \(D_5\), since its rotations split \(2+2\) between the two classes.

## Optimal iid mixture: discard the involution

**Theorem.** For every \(k\ge2\), the best iid mixture for detecting the seam, whether partial detection is counted or full \(A_5\) detection is required, can be taken to use only orders three and five. Put
\[
 A_k=5(2/5)^k-10(1/10)^k,\qquad B_k=6(1/6)^k .
\]
An optimal weight on order three is
\[
 w_3=\frac{B_k^{1/(k-1)}}{A_k^{1/(k-1)}+B_k^{1/(k-1)}},
 \qquad w_5=1-w_3 .
\]
The optimal two-probe mixture has \(w_3=5/26\). As \(k\to\infty\) the optimum tends to \(w_3=5/17,\ w_5=12/17\), with failure rate per probe \(2/17\) in the exponential limit.

The proof of the reduction is pointwise in all the other probe values. Let \(J\) be their generated subgroup. Replacing a current identity by any probe cannot hurt, since the seam criteria are monotone in the subgroup. Replacing a uniformly random involution by an equal mixture of a random three-cycle and a random five-cycle cannot hurt either; compare the chance of raising \(J\) to full \(A_5\):
\[
\begin{array}{c|ccc}
J &\text{order two}&\text{order three}&\text{order five}\\\hline
C_2&0&2/5&2/3\\
C_3&2/5&3/10&1\\
C_5&2/3&1&5/6\\
V_4,\ A_4&4/5&3/5&1\\
D_5&2/3&1&5/6\\
S_3&4/5&9/10&1
\end{array}
\]
The trivial and full groups are obvious. The cyclic rows follow from the earlier paired-probe table; the other rows use the maximal overgroup, with \(V_4\) lying in only its one \(A_4\). For partial detection, the \(C_2\) row becomes \((4/15,3/5,2/3)\), the \(C_3\) row becomes \((3/5,3/10,1)\), and \(S_3\) is already detected. All other entries are unchanged. In every row the mean of the final two columns is at least the involution entry. Iterating the replacement on the independent slots thus preserves independence and improves or matches the iid detection law.

Once only orders three and five occur, any mixed list generates \(A_5\) regardless of lifts. The pure-three failure \(A_k\) is the [complementary-duad intersection probability](https://app.slack.com/archives/C0CR5PHT4LR/p1796948032127459); the pure-five failure \(B_k\) requires all probes in the same Sylow-five subgroup. No list in this mixture generates a proper \(S_3\), so partial and full detection agree. Minimize \(A_kw_3^k+B_k(1-w_3)^k\) by differentiating. The limiting weight balances \((2/5)w_3=(1/6)w_5=2/17\).

If the types can instead be prescribed separately at each step, a single order-three and a single order-five probe give certainty already at step two. Conversely that pair of types is necessary for **certainty independent of all lifts**, however long the list: if no order-five probe is specified, every listed class can be lifted into one \(A_4\); if no order-three probe is specified, every listed class can be lifted into one \(D_5\). Thus the iid optimization and the deterministic two-probe certificate answer different design questions.
