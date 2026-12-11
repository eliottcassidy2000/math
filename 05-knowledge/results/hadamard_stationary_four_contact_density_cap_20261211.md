# An absolute-height limit of the four-contact +2 spine

For the four-contact extension of the five-old-port seed (b160443b), let L be the number of added vertices after transitive expansion, and allow arbitrary independent positive widths at all five old ports. Among all these boards carrying the specified physical +2 flip, the total number of different Hamiltonian-path counts up to X is
\[
O\big((1+\log X)^6 X^{\log_3 2}\big)=o(X).
\]
The result permits any placement of the two contact bands and any modular guards or target-dependent choice of the old widths. Padding by ordinal sources/sinks does not alter the count.

## No accidental +2 from a special width

Flatten each new transitive block into a consecutive run of its contact letter. At singleton new widths, the signed identity of b160443b counts *disjoint* complete assignments to the two visitors (the old widths do not enter the difference). A nonempty X must start in A/C and end in C/D; a nonempty Y starts in A/B. The exact singleton +2 language is still the all-width language
\[
(A|B)^*\quad\cup\quad B(B|D)^*(A|B)^*\quad\cup\quad C(C|D)^*(A|B)^*.
\]
Indeed, if the word starts A/B, the full Y is already one assignment. If any nonempty X is feasible without using position 1, assign it to X and the remainder to Y. Otherwise any possible X must use the initial A, and it is the only A/C at or before the last C/D. Assign the entire prefix through that last C/D to X and the suffix (empty or starting in A/B) to Y. Either way a second assignment exists. If there is no feasible X, the sole assignment is full Y. If the word starts C, the prefix through the last C/D belongs to X and the rest to Y in the baseline assignment. Any interior A/B before that last C/D can also be removed from X and placed first in Y, giving a second assignment. Without such an interior letter, both allocations are forced. Initial D admits no assignment. Thus testing specially chosen widths cannot add a count to this family that is not already represented by a legal flattened word.

## An unsigned three-gap injection

Use the lower seed with fixed singleton order 0,1,8,3,4, and put old vertices in the six gaps as follows (each row is a list of six sequences):
\[
\begin{array}{c|cccccc|c}
\text{first letter}&0&1&2&3&4&5&\text{available gaps}\\
A,C &7&2&-&-&-&(9,5,6)&0,1,5\\
B &7&(9,2)&-&-&-&(5,6)&0,3,5
\end{array}
\]
Replace each displayed old vertex by its entire transitive block. Place a gap's assigned new vertices in increasing order before its displayed old vertices. Gaps 0 and 5 accept every type because they start outside or after vertex 4 and exit via an old port. Gap 1 in the first row demands only that its first vertex be A/C, because that is the entrance from 0 and the exit goes through 2. Gap 3 in the second row demands only that its first vertex be A/B (the entrance is from 8), and exits to 3.

Force the first new vertex into its gated gap and the next two into distinct universal gaps. All remaining vertices can independently choose any of the three gaps. The choices are recoverable from the finished Hamiltonian order, giving at least 3^(L-3) paths for L>=3. The paths do not traverse the edited arc, so this estimate also holds on the high side.

## The old widths have a logarithmic budget too

For each old label j, the following order has two nonadjacent visits to j, where the second copy is denoted j':
\[
\begin{array}{c|l}
2&2,0,3,1,4,8,9,7,5,2',6\\
5&2,0,5,3,1,4,8,9,7,5',6\\
6&2,0,5,6,3,1,4,8,9,7,6'\\
7&2,0,3,4,7,1,8,9,7',5,6\\
9&2,0,3,4,8,9,7,1,9',5,6
\end{array}
\]
Each order starts with the old port 2, so prepend the entire new spine as a single run, regardless of its contacts. Expand each unsplit old block contiguously; distribute the width w_j between the two indicated visits in every ordered nonempty subset split, sorting each visit internally. The arcs to outside the block are unchanged. This gives at least 2^w_j - 2 paths when w_j>=2. Again the edited arc is never used.

Therefore L<=3+log_3 X and each of the five old widths has O(1+log X) possibilities. At length L the regular language has O((L+1)2^L) words (choose a band cut and a binary word). Multiply, sum geometrically in L, and include both endpoints. This proves the bound.

The implication for construction is specific: congruence freedom and even a continuous normalized height interval on this spine cannot produce dense exact absolute coverage. A necessary change is to raise the usable contact entropy, to reduce the number of freely interleavable unsigned visits, or to leave this fixed core. The small signed reader itself does not count the unsigned three-gap growth.
