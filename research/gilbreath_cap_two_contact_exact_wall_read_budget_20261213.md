# Exact wall-read budgets for capped Gilbreath contacts

Start with the [first-hit strip transfer](https://github.com/eliottcassidy2000/math/commit/dd114d872054720e8ea2ad9d6444546ed0ee2c02) and [block inversion at dyadic width](https://github.com/eliottcassidy2000/abstract-structures/commit/208452b6644e650afd0befd38df4d75c382959bc). Work inside a wall parity-zero interval [a,h) after the initial interior signal has expired. Let x_s be the height-two flag in column r at eligible times s+r<h and y_t the height-two flag at the wall. The exact causal transfer is
\[
 Y(z)=\frac{z^r}{(1+z)^r}X(z)\quad\text{over }\mathbb F_2,
\]
truncated at the right end of the block and with indices relative to a. The coefficient at age k≥r is binom(k−1,r−1), as in the [first-hit proof](https://github.com/eliottcassidy2000/math/commit/dd114d872054720e8ea2ad9d6444546ed0ee2c02); the common block horizon means the truncation cannot alter any coefficient needed inside the block. Consequently
\[
 x_s=\bigoplus_{j\subseteq_{\rm bits}r} y_{s+j}.
\]
Indeed z^r X=(1+z)^r Y, and (1+z)^r is the product of terms (1+z^(2^i)) over the set bits i of r. Reflecting a submask by j↦r−j permutes the same set. In particular the wall reads for one late contact cost exactly 2^popcount(r), not r+1. Every active bit is a two-input XOR, so the [marked tournament chart](https://github.com/eliottcassidy2000/abstract-structures/commit/ac0a2cdfb616e31c7989ec2b631e2ab70a6e9c7f) composes once per selected bit; the dyadic chart is one stage. A width-13 strip (1101₂) uses offsets 0,1,4,5,8,9,12,13. At a block start, any out-of-range or known-zero read is removed, not counted.

## Exact batch cost, including adaptive lower bound

For k consecutive late contacts, after the zero-padding region and with all their observations inside the block, the minimal number of individual wall reads is
\[
 Q(r,k)=k+\sum_{i:\,r_i=1}2^{\operatorname{popcount}(r\gg(i+1))}
            \min\bigl(k,\,2^i-(r\bmod 2^i)\bigr).
\]
Here the output is the entire contact block, or just whether it contains any contact. Each submask offset creates one translated interval of k observations. In increasing order of submasks a successor flips one allowed zero bit i to one and clears all lower allowed bits. The gap is therefore 2^i−(r mod 2^i), repeated once per assignment of allowed higher bits. The union has the first interval's k cells plus min(k,gap) for each successive translation. This gives the formula without generating the full mask.

To see that adaptation cannot help in the worst case, run any exact deterministic procedure on an all-zero wall. If it leaves one observation of the union unread, flip precisely that observation. Some requested contact changes from zero to one, but all queried answers are unchanged. These transcripts belong to *ordinary capped absolute-difference arrays*, not just formal wall streams: choose a top row with entries 0 or 2. After division by two this is the binary Pascal rule. Its wall at time t is the Pascal functional of the first t+1 input bits with coefficient one on the newly introduced last bit. Thus one can prescribe any finite wall word by forward substitution, including the word with precisely one flip, and set the required initial wall prefix to zero. The strip stays capped and all parities of the original heights stay even. To close the parity-zero block at a specified later time h, set the first odd top entry at index h, which cannot affect earlier reads. This lower bound is for the unrestricted bounded array, not a claim that a prime input realizes every such word.

**A reversal between individual and batch reads.** One contact takes 8 probes at width 7 but only 2 at width 8. For k consecutive late contacts the respective costs are k+7 and k+min(k,8). They tie at k=7; from k=8 onward width 7 is strictly cheaper. In general once k is at least the largest submask gap the union is an interval and the exact cost is r+k, regardless of the number of ones in the width. This is the same single-versus-joint question as in the [projective erasure atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/3bf962e195cb0749ece2ce39e1e5eb6a994ce1da), but here cost is a union of translated binary masks, not a generalized code weight.

**Replay.** For each r=1,…,64, drive the right side of a strip with 160 pseudorandom 0/2 contacts; start the interior at zero, update by adjacent absolute differences, and verify each inverse against its source (10,240 comparisons). For each such r and k=1,…,96, explicitly form {i+j: 0≤i<k, j is a submask of r}; compare its cardinality both with the gap formula and with the digit formula (6,144 comparisons). The all-prime integer problem still needs a cap and arithmetic exclusion of contacts; sparser readings do not establish either.
