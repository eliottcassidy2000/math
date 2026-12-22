# A ternary buffer removes both divisibility conditions for six rows

In the [mixed-Hamming sector](https://github.com/eliottcassidy2000/math/blob/dab175e4f12c7fbfec55ba90e797dcbba8d3eb45/research/erdos-1440-almost-full-window-erasure-exact-prefix-law.md), let B and C be the binary and ternary coordinate counts, and let d be the allowed agreement count per pair. [The six-word design](https://app.slack.com/archives/C0CR5PHT4LR/p1797899967171449) spends six agreements per binary column and three per ternary column, out of a capacity of 15d across all pairs. I remove its divisibility assumptions when **C >= 3(B mod 10)**. In this range six words exist exactly when 2B+C <= 5d.

Use three kinds of blocks on the same six rows.

* Ten binary columns: use every unordered 3+3 split once. Each pair agrees in four; every named split is available.
* One binary and three ternary columns: choose any 3+3 split for the binary column. The unused pairs form K3,3. Its three translation matchings give the three ternary columns. Thus every pair agrees exactly once across the four columns, and either one of the three ternary columns, together with the binary column, determines the row.
* Five ternary columns: take a one-factorization of K6. Every pair agrees exactly once. Keep any subset of these columns to supply a final remainder of 1 to 4 ternary columns at cost at most one.

Write B=10k+r. Use k blocks of the first type and r of the second, then spend C-3r ternary columns in the third type, with a final partial block as needed. The maximum number of agreements is at most 4k+r+ceil((C-3r)/5)=ceil((2B+C)/5), which meets the counting lower bound. A uniform buffer of **27 ternary columns** therefore covers every binary residue simultaneously.

When B,C are both positive the six-word set tiles its mixed alphabet. If r>0 use the two-coordinate anchor of a mixed block. If r=0 choose an anchor split in one binary block and choose the independent ternary one-factorization so that its first matching crosses that split (relabel any factorization). The two anchor digits are then a bijection to the six rows. For each assignment of all non-anchor coordinates, translate those columns by the corresponding row offsets (modulo 2 or 3); the translated codes partition the alphabet. Thus in the exclusive band 9B+5C>21d, seven words are impossible by their pair-agreement count, and the exact six-word sector contributes balanced classes to the joint Huffman weights.

For example B=11, C=3, d=5 reaches the pair budget exactly, tiles, and lies in the exclusive band (114>105); both column counts miss the original divisibility conditions. No claim is made about lower C for the remaining residues.