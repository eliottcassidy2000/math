# Optimal robust affine read banks for additive tournament palettes

In [Littlewood's model](https://github.com/eliottcassidy2000/math/blob/dc0d7080ff9f5162a5a3e40f3bd52f459d3a5740/05-knowledge/results/littlewood_additive_tournament_palette_quartic_smith_and_block_decoding_20261212.md), normalize a root star to zero. The variables are labels on the edges of a complete graph of m leaves, valued in a nontrivial abelian group A, with reversal acting by negation. Each incident pair of leaf edges has one rooted four-cycle read, up to overall sign. Let M=binom(m,2); the full bank has (m−2)M reads. Identify assignments differing by one common element of A[2] on all variables.

## Exact distance of the full bank

For m≥4 the minimum nonzero distance equals 2(m−2), over every nontrivial A. If m≥5 every minimum word is obtained by changing just one label, up to the common kernel. For m=3 the distance is 1 when A has an element not killed by 2, otherwise 2.

Proof. The difference word is read as a fresh assignment. First record a fact about any proper nonempty subset S of leaf edges: its cut in the line graph has size sum_v d_S(v)(m−1−d_S(v)). In the red/blue coloring defined by S there must be at least two mixed leaves: all pure leaves share a color, so one lone mixed leaf is impossible. Each mixed leaf costs at least m−2. If m≥4, equality entails precisely two mixed leaves, with all other leaves pure of the same color, hence S or its complement is the one edge between the mixed leaves.

Now let S consist of variables with labels outside A[2]. If S is proper nonempty, each crossing read is nonzero, so the cut estimate applies. If S is everything, every leaf triangle contributes at least one nonzero read: the three zero equations a+b=b+c=c+a=0 imply 2a=2b=2c=0. This gives at least binom(m,3)≥2(m−2), strictly for m≥5. If S is empty, signs disappear and any nonconstant assignment has all the nonzero reads of at least one nontrivial color-class cut. A single changed label attains the claimed bound. With m=3 and some element t outside A[2], the cyclic labels (t,t,−t) give weight one.

For the equality claim with m≥5, in the proper-S case the cut must exhaust the budget. If S is co-singleton, leaf triangles avoiding the exceptional edge still force an internal nonzero read, so this is impossible. If S is singleton, the torsion labels on its complement are all equal because the remaining line graph is connected and all internal reads are zero. If S is empty, pick a color class; an extremizer has its cut exhausting the budget, making the two sides monochromatic by the same connectivity reasoning. Subtract the common torsion baseline. ∎

## Optimal sparse robust banks with bounded local decoding

Suppose A is a nontrivial finite abelian palette in which doubling is invertible. Let the m=q^d leaves be the points of F_q^d, with q≥4 a prime power, unrelated to the palette size. Each leaf edge lies in exactly one affine line. Use the full rooted read bank on every line's q leaves, but no cross-line reads. Then:

- The bank has exactly (q−2)M reads and distance 2(q−2). Its linear code over an additive palette is the direct product of independent line codes. Each contains only binom(q,2) variables.
- No bank of the permitted reads, even with repetitions, can have that distance with fewer observations: a single-site change reads nonzero in exactly the observation rows incident to that variable. Each variable must be observed at least 2(q−2) times, and each row attends to exactly two variables.
- Arbitrary mixtures of e corruptions and s known erasures are therefore uniquely decodable when 2e+s<2(q−2). With q and the palette fixed, decode each constant-size line separately by minimum discrepancy on its unerased reads; total work is linear in the number of variables. The distance also makes the uniform guarantee sharp wherever 2e+s≥2(q−2), by erasing part and splitting the remaining discrepancies of a minimum pair.

In particular, four-point geometry supplies the exact minimum 2M reads for distance 4, sufficient for one arbitrary wrong read and one known erasure. Three-point geometry in the previous result supplies noiseless distance 1 with M reads: it is not a continuation of the even-distance family. A palette with two-torsion needs extra coupling between affine lines, since each line otherwise has its own invisible bit.

Finite cross-check: the full-bank distance agrees on all 1,113,637 assignments for m in {3,4,5} and palettes Z/2,Z/3,Z/4; for m=5 all observed minimum assignments are single-label changes modulo the common ambiguity. The proof, not the census, gives the bounds.
