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