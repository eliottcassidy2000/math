# Any distance-four difference constraint has exact two-lie paired readout 3m+2

Let D be any nonempty (not necessarily linear) binary code of length m and minimum distance at least four. The unknown word consists of two halves A,B with A+B∈D; each query reads one coordinate in either half, with repeats permitted. The exact adaptive budget against two lies is **3m+2**. This answers the two-lie case of the [large-list obstruction for preassigned heavy/light banks](https://app.slack.com/archives/C0CR5PHT4LR/p1797084651065249): inspect the first reports before deciding which bits to repeat.

## Upper bound

Read all 2m bits once, obtaining A', B', and put z=A'+B'.

- **z∈D.** The only possible errors are no errors or flipping both bits in one column: two errors in different columns would move z to a distinct D word too close to it. Reread one bit per column. All-positive comparisons (agreement with the first reports) certify the uncorrected assignment. One disagreement leaves the uncorrected assignment with at most one lie left, and just one fully truthful rival at that column. Two more repetitions of that comparison settle it. Two disagreements already certify the uncorrected word.
- **z has a neighbor in D.** The correcting column is unique, and there cannot also be a distance-two correction: two such codewords would differ in at most three places. Exactly one first reply was wrong, in one of the two halves of that column. A majority of three rereads of either half finds it. This costs at most 2m+3≤3m+2.
- **z has no neighbor and z∉D.** Each candidate corrects exactly two distinct columns. The supporting pairs are mutually disjoint; if two supports overlapped, their D words would be at distance two. No further lies remain. For each supporting pair, reread both bits of one nominated column. Either both are unchanged and the pair is eliminated, or one changes and the pair is identified. One read in the other column establishes which of its half-bits was wrong. At most m+1 further queries are needed.

Here two lies in the first stage mean two distinct bits were corrupted, because each is read exactly once. The decoder can enumerate D's local neighborhood by testing the O(m²) words at distance at most two from z; it does not need to enumerate the whole code.

## Lower bound

Fix a truthful execution on one valid word. Flipping both half-bits in any one column leaves A+B unchanged; hence the truthful branch must query each column at least three times, or that paired flip could mimic it with two lies.

Suppose the cap is 3m+1. If a truthful path extends past query 3m, roll back its final query. If that query gave a column exactly its third read, flip its reply: the original has one lie left, and the paired-flipped word can also give that transcript with exactly two lies spent. With no reads left they cannot be distinguished. Thus the prefix of length 3m has exactly three reads per column. Now flip reply 3m on that prefix. In its column the same two candidates survive, with one and zero lies left, respectively. One further read cannot distinguish them, since the original can imitate the rival's answer. This also covers a truthful path stopping at 3m. Therefore 3m+2 is necessary.

The result applies in particular to the extended Hamming example regardless of the size of the fixed-bank obstruction. It concerns coordinate reads in a paired code, not the number of reads required to recover prime gaps.

## Generalization: every lie budget e

The exact cost is **m(e+1)+e for every e≥1**, even for nonlinear D. For odd e the uniform initial bank of (e+1)/2 reads per bit already works: distinct compatible candidates must differ on exactly one opposite pair, as two such differences or a change in the sum contributes ≥2(e+1) to their initial distance. Thus at most two candidates survive. Their combined remaining lie budget is at most e−1, so e reads of a distinguishing bit suffice.

For even e=2k, read every bit k times. There are two cases.

1. **All first blocks are unanimous.** Compress them to A',B'. The two-lie decoder still works with rescaled budgets: one wrong unanimous bit costs k lies and two cost all 2k. For z∈D, read one per column and, if one discrepancy appears, reread that bit e times. For z at distance one, reread either half at the suspect column e+1 times and take a majority, costing at most m+e extra. At distance two all rivals are truthful; the disjoint-pair procedure costs at most m+1 extra.
2. **Some first block is nonunanimous.** Choose either bit per column to read once more. The resulting heavy/light bank has distance at least e+1. In a list of three compatible candidates, no pair can differ by an opposite-pair flip. Indeed, if x and y differ by that flip, a third z differing from x by an opposite-pair flip would need a different column and be too far from y; a z differing from x by a change in the sum would have to differ only at light coordinates, but then its difference from y changes the sum and includes a heavy coordinate, also too far. These are the only types of differences at distance ≤2e by the distance-four hypothesis. Hence in any triple every pair is at distance exactly 2e (four light coordinates), forcing each candidate to have spent all e lies and their lie sets to be pairwise disjoint. At every repeated report position the observed answer therefore equals the majority of the three candidates' predicted answers. This predicts the same answer throughout each repeated block, contrary to the observed nonunanimous block. So at most two candidates survive, and e rereads of a bit on which they differ are enough since their combined remaining lies are at most e−1.

For the lower bound let L=m(e+1). Along any truthful path each column must be read at least e+1 times because flipping its two bits preserves the constraint. Under a cap L+e−1, roll back each of the last queries after L: if its column currently has just e+1 reads, reverse that reply. The original assignment with e−1 lies left can imitate the paired alternative's truthful continuation, with no more than e−1 replies left. Thus rollback preserves the minimum. At prefix L every column has exactly e+1 reads; reverse its final reply and apply the same indistinguishability. This proves the claimed lower bound.

The unanimous/nonunanimous split eliminates the large fixed-bank list without any linearity or assumptions on the weight-four supports.
