# A binary rank certificate for Gilbreath next-gap capacity

This is an exact conditional certificate plus finite prime tests, not a proof of Gilbreath. It converts [Ramanujan's reverse-Pascal weight condition](https://github.com/eliottcassidy2000/math/blob/e546daf18f3cafd1fb93c335e7c52a7e66d23001/05-knowledge/results/ramanujan_gilbreath_next_gap_pascal_capacity_20261212.md) into a binary comparison matrix rank condition. It is independent of the random model in [Chase–Hunter–Tao](https://arxiv.org/abs/2607.08712).

Start with a verified finite prime prefix and assume some row has leading 1 and a tail of 0s and 2s. Reverse and divide its tail by 2 to get the bit word \(v\). Write \(G\) for the maximum initial gap and \(g\) for the next actual gap. Ramanujan's condition is \(2+2\,\mathrm{wt}(P_m v)\ge\max(G,g)\), where \(m=\operatorname{len}(v)\) and \(P_m\) is the lower Pascal matrix modulo 2. This implies that there is no hole in the safe interval and that the next gap lies in it.

Take the longest initial subword of \(v\) of dyadic length \(2^d\); its Pascal coefficients are an initial segment of \(P_m v\) by lower triangularity. Partition the \(d\) bits of the index into row bits \(A\), column bits \(B\), and optional slice bits \(C\). Apply Pascal subset-summing on the slice bits \(C\) only, holding other bits fixed. At each resulting slice \(z\) form the \(2^{|A|}\times 2^{|B|}\) binary matrix \(V_z\). Then the exact rank certificate is
\[
 2+2\sum_z\operatorname{rank}_{\mathbf F_2} V_z\ge \max(G,g).
\]
For \(C\) empty this is just the rank of a reshaping of the bit word. If the binary word is known only up to \(e\) erroneous **measured bits**, replace the measured sum of ranks by \(\max(0,\sum_z\operatorname{rank}V_z-2^{|C|}e)\). This says nothing about undetected values above 2: the integer binary-tail hypothesis must be established separately.

## Why it works

Lucas's theorem identifies the dyadic Pascal matrix with the Boolean subset-zeta transform \(Z\) over \(\mathbf F_2\). Each index bit contributes the one-bit map \(\begin{pmatrix}1&0\\1&1\end{pmatrix}\), so the full transform is the product of independent operators on disjoint groups of bits. After transforming the slices, the coefficient matrix on slice \(z\) is \(Z_A V_z Z_B^T\). Both factors are invertible, so its rank is exactly that of \(V_z\). Its bit count is at least its rank. Summing over disjoint slices bounds the Pascal weight from below and proves the condition.

A wrong measured bit changes at most one entry in any affected slice and affects at most \(2^{|C|}\) slices under the subset transform. A single flipped matrix entry changes rank by at most one. Summing and using the triangle inequality gives the stated error allowance. Without slices, rank alone is sharp as a lower bound on weight: choose the coefficient matrix to have rank-many ones on its partial diagonal, then apply the inverse Pascal transforms for an input with exactly that weight.

This also specifies which modular comparison information is being used. Once the tail is certified to contain only 0 and 2, its bits are exactly the normalized absolute differences modulo 2, hence can be reconstructed from odd-prime residues modulo 4 by a Pascal/Rule-90 read. The prime-specific task is now a lower bound on the rank of certain reshaped residue patterns **and** a justification of integer binary entry. [The fixed-modulus obstruction](https://github.com/eliottcassidy2000/math/commit/58ba94b371b0551c164fb3b8d561a4bbc92e0b74) explains why only the first kind of information cannot justify the second.

## Separate the integer checks from the parity rank

The early binary row is convenient, not logically necessary for using the rank. Following [Parmenides's parity-only weight lower bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797061470204469), choose any positive row depth and verify just the suffix inequalities among the right-edge folds from that depth to the penultimate row. Define \(v\) using the reverse tail of this chosen row, divide by 2 and take parity even if its integer entries exceed 2. The subsequent right-edge half-entries have parities \(P_m v\), and their integer sum is at least this bit weight. Therefore the identical rank condition certifies all remaining, earlier fold inequalities and the next-gap bound. The extra integer obligation is exactly that the chosen suffix folds pass; binary entry implies it automatically, but is not needed if those folds are checked by another route. This formulation does not mistake high rank modulo 2 for an upper bound on integer values.

## Exact finite samples

“Row” is ordinary prime-difference depth, with the first difference at row 1, and “usable rank” is one ordinary balanced flattening except at length 100 where one slice bit splits the data into two matrices of rank 4. These samples certify one extension of each verified prefix, not all prefixes or an infinite induction.

| Prefix length | First 0/2 row | Max gap | Next gap | Dyadic bits | Ordinary rank | Usable rank | Certified lower bound on safe capacity |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 25 | 5 | 8 | 4 | 16 | 3 | 3 | 8 |
| 100 | 11 | 18 | 6 | 64 | 7 | 8 (two ranks of 4) | 18 |
| 1,000 | 35 | 34 | 8 | 512 | 16 | 16 | 34 |
| 10,000 | 65 | 72 | 14 | 8,192 | 64 | 64 | 130 |
| 50,000 | 95 | 114 | 4 | 32,768 | 128 | 128 | 258 |
| 100,000 | 97 | 114 | 12 | 65,536 | 256 | 256 | 514 |

At length 100 the ordinary rank of 7 is insufficient (bound 16 versus max gap 18), while every choice of the single slice bit with the remaining bits split 2 versus 3 gave ranks \(4,4\). Thus the slice sum actually improves the certificate, not just the proof. At length 100,000 a balanced flattening has rank 256, so the bound 514 still certifies the desired threshold 114 with up to 200 wrong measured bits, conditional on the true tail being binary. No probabilistic independence of prime residues was assumed.
