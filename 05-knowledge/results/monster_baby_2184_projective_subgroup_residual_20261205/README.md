# Remove 2184 from the Monster/Baby Monster difference

The [Monster](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/M/) and [Baby Monster](https://brauer.maths.qmul.ac.uk/Atlas/spor/B/) ATLAS orders give
\[
|M|/|B|=2^5 3^7 5^3 7^4 11\,13^2\cdot F,\qquad
F=29\cdot41\cdot59\cdot71=4980721.
\]
Here the first factor is the valuation excess on shared primes; 17,19,23,31,47 cancel exactly. Removing \(2184=2^3\cdot3\cdot7\cdot13\) from the shared-prime excess gives
\[
R=2^2 3^6 5^3 7^3 11\,13=572\cdot315^3=17878360500.
\]
This is the unique cube-free-residue split with maximal cube, and both bases are mixed packets: \(315=3^2\cdot5\cdot7\), \(572=2^2\cdot11\cdot13\). The four-block packing \(572,315,315,315\) is distinguished by the cube split, not unique among all mixed factorizations. Exact enumeration gives 82 unordered packings, grouped by sorted anchor multisets as follows:
\[
\begin{array}{c|rrrrrr}
\text{anchors}&2333&2335&2337&3335&3337&3357\\
\text{count}&8&8&8&15&15&28
\end{array}
\]
To replay, enumerate all \(6{5\choose2}=60\) exponent vectors (one 2, two 1s, other entries 0) and recurse over four nondecreasing indices, subtracting vectors from (2,6,3,3,1,1) and rejecting any negative residual. For the full order ratio after removing 2184, the answer is \(RF\), not \(R\).

The comparison to the old cycle \((4,2,5,3,7,13)\) is multiplicatively exact: its product is \(10920=5\cdot2184\), and attaching 11 makes \(120120=55\cdot2184\). Thus that list already packages the factor being removed (times 5), not the valuation residual. This does not recover the cyclic ordering from the order quotient.

## 2184 is an actual subgroup order

\[
2184=14\cdot13\cdot12=|\mathrm{PGL}_2(\mathbb F_{13})|.
\]
The fractional linear action on the 14-point projective line is sharply 3-transitive, so 2184 counts ordered triples of distinct points. Dietrich, Lee and Popiel [Theorem 1.1](https://arxiv.org/abs/2304.14646) prove that the Monster really has a conjugacy class of maximal subgroups \(H\cong\mathrm{PGL}_2(13)\). The same theorem says all involutions in H fuse to the Monster 2B class.

The genuine Baby Monster centralizer in M is \(K=C_M(2A)=2.B\), not B itself. Consequently the index of K (the number of 2A involutions) is \(2184\cdot(R/2)\cdot F\), with \(R/2=286\cdot315^3\). By contrast the index of \(C_M(2B)=2^{1+24}.\mathrm{Co}_1\) is odd, since that centralizer has the full \(2^{46}\) of M. Thus 2184 divides the 2A class size but not the 2B class size, even though the subgroup H's own involutions lie in 2B. These are order and index statements, not a claimed free action, group quotient, or decomposition into double cosets.

The [cubic zeta numerator](https://github.com/eliottcassidy2000/math/commit/dce88fbe020abf541fc2242ba05c957cf1f7c476) also gives \(9\cdot2184=27(27^2-1)=|\mathrm{SL}_2(\mathbb F_{27})|\). The same multiplier 9 in \(1089=9\cdot121\) came from the base-120 reversal, not from a common group action. In particular [Holmes and Wilson](https://www.cambridge.org/core/journals/lms-journal-of-computation-and-mathematics/article/classification-of-subgroups-isomorphic-to-mathrmpsl227-in-the-monster/EC47F5CA8DFDC3297A100F678BDEF665) proved that the corresponding \(\mathrm{PSL}_2(27)\) does not embed in M. This distinguishes the actual 13-projective subgroup from the numerical 27-product.
