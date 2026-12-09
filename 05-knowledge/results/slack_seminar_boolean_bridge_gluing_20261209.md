# Boolean bridge gluing: exact segment states, probe rank, and Möbius readings

Generalize the [prime-ending bridge seam](slack_seminar_endings_bridge_finite_memory_obstruction_20261209.md) and [Euler's nine-state minimality](https://app.slack.com/archives/C0CR5PHT4LR/p1796856770383589?thread_ts=1796855245.499679). The alphabet has two distinct anchors \(a,b\) and \(d\ge1\) colors \(E\). A bridge is the interval between successive anchors. Its mask is the subset of \(E\) occurring between them. Its contribution is positive for \(b\to a\), negative for \(a\to b\), and zero for equal anchors. Ignore the empty mask in the output.

## Exact two-sided segment profile

For an open segment keep its internal bridge counts. Apart from those counters the sufficient boundary profile is:
- with no anchor: its entire color mask;
- with at least one anchor: the first and last anchors, and the masks of the leading and trailing color runs.

The merge adds one bridge between two anchored segments, with mask equal to the OR of the trailing and leading masks. An anchorless segment instead ORs into an appropriate exterior mask. This produces an associative operation because it returns the exact profile of concatenation.

These profiles are also necessary in the following context-equivalence sense: two segments are equivalent if, for all words placed on the left and right, the *additional* bridge counts involving the segment boundary are identical (subtract the internal counts of all three supplied words). In fact, profiles can be distinguished using **only the full-mask signed counter**. For two different trailing masks with the same last anchor, choose an element \(i\) in their symmetric difference and append all colors other than \(i\), followed by the opposite anchor. Exactly one union is full. If the last anchors differ, append all colors followed by one of the two anchors. Exactly one produces a nonzero charge. Use the reversed tests for the leading mask and first anchor. An anchorless segment produces no additional bridge with a right context alone; an anchored one can be made to do so. Two anchorless masks are distinguished by opposing one-anchor contexts with all colors except a distinguishing \(i\) between the anchors. All the profiles are realizable: to make an anchored profile, place its two masks before and after the prescribed anchors. Hence the exact number of inequivalent segment boundary profiles is
\[
 2^d+2^{2d+2}.
\]
For the prime-ending example \(d=2\), this is 68 profiles for arbitrary two-sided concatenation, compared with 9 states for left-to-right emission. The counts address different tasks.

## Linear probe rank

For fixed facing anchors, the full-mask joint readout on the two boundary masks \(U,V\) is \(K_{U,V}=\mathbf1\{U\cup V=E\}\). Under the bit coordinates of subsets, \(K\) is the \(d\)-fold Kronecker product of \(\begin{pmatrix}0&1\\1&1\end{pmatrix}\). Its determinant is a unit over the integers, so even this single output has seam rank \(2^d\) over every field. An exact linear factorization using separately computed boundary features cannot reduce that dimension. This is compatible with storing a single mask in \(d\) binary bits; nonlinear bit storage and linear factorization are not the same budget.

## Closed words and Boolean inversion

For each \(S\subseteq E\), delete the colors in \(S\) and let \(J_S\) be the signed direct \(a\to b\) current of the resulting closed word. If \(q_T\) is its original signed bridge count for nonempty mask \(T\), then
\[
 J_S=J_\varnothing-\sum_{\varnothing\ne T\subseteq S}q_T.
\]
Deleting colors creates a new direct transition exactly for the masks contained in \(S\), with opposite sign by the convention above. Boolean Möbius inversion thus recovers the \(2^d-1\) independent counters from the deletion currents. Their independence is witnessed by choosing a cycle with one direct \(a\to b\) transition and one \(b\to a\) bridge using just \(T\); concatenate at \(a\). Each nonempty \(T\) gives one unit vector. No smaller family of linear counters works on all cyclic words.

All results are combinatorial about arbitrary words; transferring distribution statements to primes still requires arithmetic.
