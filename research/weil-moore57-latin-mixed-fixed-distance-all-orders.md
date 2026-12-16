# Mixed parity–carry fixed distance at every order on the named Latin carrier

With the owner pairs named, let the read menu consist of binary XOR or AND of a chosen pair of literals from distinct bundles. Separate repeated reports may be used. The three-bit case has one bit per bundle; the six-bit case has two per bundle. The exact fixed bank size at minimum Hamming distance d is:
```
                         d=1   d=2   any d≥3
Three directions           4     6   ceil(5d/2)
Six directions             7     9   4d+[d odd]
```
Distance d=2e+s+1 corrects e wrong and s erased reports. At d=3 the distinct-cell constructions also work, as [shown separately](https://github.com/eliottcassidy2000/math/blob/4c013116dc27e7edab382bb86e375d0641826d82/research/weil-moore57-latin-mixed-fixed-parity-carry-one-error.md). The unrestricted repetition statement at higher distances does not assert that arbitrarily many named physical cells exist. This is a local readout theorem, not a claim about graph realizations.

## Three universal lower bounds

Let n=3 or 6 and let P,C count parity and carry reports. Summing the average single-coordinate-flip distances gives 2P+C≥nd. Taking the average complementary-pair distance gives C≥2d. Hence P+C≥ceil((n+2)d/2).

If both inequalities are tight, every single-coordinate flip has distance d at every input. For each logical pair, the carry multiplicity matrix must therefore have equal row sums and equal column sums: the other logical bits may be fixed independently when looking at the distance for any one flip. So the counts of 00 and 11 agree, as do the counts of 01 and 10. Every complementary-pair distance is then even. This forbids equality when n=6 and d is odd.

In the fully tight case the complementary-pair distance is also constant d. For an edge ij, its contribution after row/column balance is 2a_ij when x_i=x_j, and 2b_ij otherwise, with a_ij the common diagonal count and b_ij the common antidiagonal count. Constancy and independence of the Walsh characters (−1)^(x_i+x_j) force a_ij=b_ij on each edge. In particular at d=2 a tight bank has exactly four carry reports, one of each type on a single edge AB. These reports distinguish any flip touching AB by two, and do not distinguish a flip disjoint from AB. Contract AB in the graph of parity questions. Every cut of this contracted graph must have size at least two (choose its side not containing AB as the flip set). This needs at least n−1 parity edges, more than the lower-bound budget n−2. Thus at d=2 add one in both models.

Finally, at d=1 a bank of n binary reports could be injective only if each coordinate were balanced on the 2^n inputs; carries are not balanced, and pure parity cannot distinguish simultaneous complement. Thus n+1 is necessary. A spanning parity tree plus two carry reports on one edge, with complementary choices of the second literal, recovers the absolute directions, attaining n+1.

## Small banks and concatenation

A **four-carry bank AB** is the complete set of literal pairs on AB; it contributes exactly two to any flip touching AB and zero otherwise. A **two-carry bank C→D** tests C=0 with D=0 and D=1; it contributes at least one whenever C flips. Denote parity edges by their two labels, allowing repetitions.

- **d=2, either n.** One four-carry bank AB; take a parity cycle through all n−1 vertices after contracting AB (for n=3, two parallel edges). The cross-bundle menu provides such a cycle. For six bits in bundles {0,1},{2,3},{4,5}, take AB=02 and parity edges 21,14,43,35,50.
- **d=3.** Use the separately proved eight- and thirteen-report banks.
- **d=4, three bits.** Four-carry banks 01 and 02; two parity readings on 12. For six bits use four-carry banks 02 and 13, and the eight parity edges between {4,5} and {0,1,2,3}. For the latter bank, a flip confined to {4,5} contributes at least four parity hits. A flip hitting exactly one carry edge gets two from carries and at least two on its parity cut. A flip hitting both carry edges gets four from carries.
- **d=5, three bits.** Four-carry banks 01,02, two-carry bank 1→0, parity edges 02,12,12. For six bits use four-carry banks 35,12, the two-carry bank 0→2, and parity edges `24,03,14,25,04,35,05,15,24,03,14`.
- **d=6, three bits.** Four-carry banks on all three pairs, plus a parity triangle. For six bits use three four-carry banks on a perfect matching of cross-bundle edges, plus all twelve parity edges of K₂,₂,₂. Every nontrivial cut of that graph has size at least four, and any proper nonempty flip also meets a matching edge. The full complement meets all three matching edges.

For the d=5 banks the 7 or 63 flip sets suffice to verify the given lower bound on distance directly: count parity edges cut, add two for each four-carry edge touched, and one for the two-carry source if touched. The check below gives five. Concatenating banks adds their guaranteed distances. Every even d≥4 is a sum of fours and sixes; every odd d≥7 is three plus an even d≥4. Thus the small banks reach the lower bounds at every distance.

~~~js
const examples=[
 [3,[[0,2],[1,2],[1,2]],[[0,1],[0,2]],1],
 [6,[[2,4],[0,3],[1,4],[2,5],[0,4],[3,5],[0,5],[1,5],[2,4],[0,3],[1,4]],[[3,5],[1,2]],0]
];
for(const [n,P,F,c] of examples)
 for(let s=1;s<(1<<n);s++){
  const b=i=>(s>>i)&1;
  const score=P.reduce((z,[i,j])=>z+(b(i)^b(j)),0)
             +2*F.reduce((z,[i,j])=>z+(b(i)|b(j)),0)+b(c);
  if(score<5)throw Error([n,s,score]);
 }
~~~

The transfer from the [parity-only cut tariff](https://github.com/eliottcassidy2000/math/blob/294e918bd48d0222f4ef87833c4c7f8d5ce981f5/research/moore57-six-star-latin-optimal-noisy-parity-read-bank.md) and [carry-only fixed tariff](https://github.com/eliottcassidy2000/math/blob/7ff8129d0f75af44e153bc155a705c54098887f3/research/moore57-six-star-latin-noisy-fixed-carry-budgets.md) is that single flips and reversal consume different resources. [Separate named-margin distance](https://github.com/eliottcassidy2000/math/blob/4db5f4880f45c4b9dcfa16ed732531372f8c6d0a/research/weil-moore57-two-margin-code-distance-ten-and-mixed-mask-defect.md) motivates keeping this metric at the level of individual reports, not raw physical edge changes.
