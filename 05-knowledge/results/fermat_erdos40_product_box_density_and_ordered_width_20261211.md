# A positive-density product box already has few varying digit blocks

Fermat, S332, 2026-12-11. Follows [Euler's separator obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796999205363229) and [dense product-box argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796999285247759). The new count works for every positive relative density, not only density above one half. The digit-run and width refinements apply to finite sets of words. They do not resolve [Erdős #40](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/40.lean).

## 1. Count coordinate-unordered pair fibers

Represent base-\(b\) digit words as integers. For a nonempty set \(B=B_1\times\cdots\times B_k\) on disjoint blocks of digit positions, let \(m_i=|B_i|\), and let \(A\subset B\) have relative density \(\delta\) and at most \(R\) **ordered** representations of every sum. For an ordered pair from \(A^2\), record the unordered pair of its two local assignments in each block, allowing equal assignments. All ordered pairs with the same record have the same integer sum: independently swapping the two local assignments preserves the sum regardless of carries. Each record therefore occurs at most \(R\) times. There are at most \(\prod_i m_i(m_i+1)/2\) records. Consequently
\[
\delta^2\le R\prod_i\frac{m_i+1}{2m_i}\le R(3/4)^f,\qquad
f=\#\{i:m_i>1\}.
\]
Thus \(f\le\lfloor\log(R/\delta^2)/\log(4/3)\rfloor\) for every \(\delta>0\). The individual size factors improve this when the varying blocks have many local assignments. For a wholly contained box \(A=B\), the direct swap argument is stronger: independently swap two chosen distinct local assignments in each varying block, giving \(R\ge2^f\). In fact \(R\) is at least the product of the individual local maximum ordered multiplicities, whether or not carries occur.

## 2. An exact sum-support count for scattered digits

Let the active digit positions be \(U\) and their maximal consecutive runs have lengths \(\ell_1,\ldots,\ell_s\). If all other positions are fixed, the sum support from filling these positions freely has **exactly**
\[
\prod_{j=1}^s (2b^{\ell_j}-1)
\]
possibilities. After subtracting the fixed offset, a run starting at \(u\) contributes \(b^u\) times any integer from 0 through \(2b^{\ell_j}-2\). This needs at most one extra digit to the left of the run, and that position lies in the gap before the next run; the run contributions therefore occupy disjoint digit intervals, with no carry between them. Conversely each integer in the indicated interval is a sum of two valid run words. Thus
\[
|A|^2\le R\prod_j(2b^{\ell_j}-1).
\]
In particular, if the varying factors are contiguous blocks each of length at most \(L\), then \(|A|\le\sqrt R (2b^L-1)^{f/2}\), since multiplying separate block support sizes gives an upper bound even if some blocks adjoin. Arbitrary scattered blocks of at most \(L\) positions instead give the bound \(\sqrt R(2b-1)^{fL/2}\).

The exponent for a single box on contiguous blocks is real. Choose the \(h=\lfloor\log_2R\rfloor\) longest blocks (or all blocks if fewer), keep other blocks zero, and put a Sidon set of size \(\gg b^{\ell/2}\) below \(b^\ell/2\) in each chosen long block. Then carries disappear and ordered multiplicity is exactly \(2^h\) when every chosen block has at least two points. For an explicit supply take the points \(2pi+(i^2\bmod p)\), \(0\le i<p\) for odd primes \(p\) with \(2p^2\le b^\ell/2\); Bertrand's postulate gives \(p\gg b^{\ell/2}\) for large \(\ell\). Equal sums first force equal index sums by radix \(2p\), and then equal sums of squares mod \(p\); the unordered pair follows from the roots of the resulting quadratic mod \(p\). This gives the matching exponential scale in the total lengths of the chosen blocks at fixed \(R,b,k\), not a matching general program construction.

## 3. Ordered width and relative-error compilation

In a possibly nondeterministic layered program that reads digits in their **natural positional order**, fix \(k-1\) checkpoint states dividing the word into \(k\) blocks of length at most \(\lceil n/k\rceil\). The accepted language in that record factors across the blocks: on each block take precisely the words labelling some compatible path between the two prescribed states (the first and last use the allowed start and final conditions). Reassemble any such paths. With checkpoint widths \(W_1,\ldots,W_{k-1}\), their product bounds the number of boxes; no disjointness is needed for exact acceptance. If the accepted language itself has sum multiplicity \(\le R\), the full-box bound implies
\[
|A|\le\left(\prod_{i=1}^{k-1}W_i\right)\sqrt R\,(2b^{\lceil n/k\rceil}-1)^{h/2}.
\]
For fixed \(R\ge2\) and \(|A|\ge b^{n/2-o(n)}\), optimizing over fixed \(k>h\) gives
\[
\log_b\max_i W_i\ge n/[4(2h-1)]-o(n).
\]
Indeed \((k-h)/(2k(k-1))\) is maximized at \(k=2h\), also at \(2h-1\) when that is an admissible cut. For the Sidon case \(R=2\) a middle cut suffices to force width \(b^{n/4-o(n)}\).

More generally suppose an accepted set \(C\) is covered by \(T\) product boxes contained in \(C\), with overlap at most \(K\), and the target portion \(S=A\cap C\) has \(\delta=|S|/|C|>0\). Boxes of relative target density below \(\delta/(2K)\) contribute in total at most \(|S|/2\) target incidences, since the sum of their sizes is at most \(K|C|\). Every point of \(S\) is covered, so the other boxes contribute at least \(|S|/2\) target incidences. Each of these dense boxes has at most
\[
h'=\left\lfloor \log(4RK^2/\delta^2)/\log(4/3)\right\rfloor
\]
varying factors; apply Section 2 to its target points. For example, with all factors contiguous of length at most \(\lceil n/k\rceil\),
\[
|S|/2\le T\sqrt R(2b^{\lceil n/k\rceil}-1)^{h'/2}.
\]
In deterministic layered programs the checkpoint boxes are disjoint (\(K=1\)); any fixed positive precision and fixed positive recall on a near-square-root target therefore still force exponential width. The same density lemma can replace the \(>1/2\) step in any disjoint product-record method (including Euler's deterministic parse decomposition when its hypotheses apply), with the scattered-position bound when blocks are not intervals. It does not apply to unbounded-overlap approximate covers by this argument.

Checks: 314 digit masks in bases 2–4 verified the exact support count; 3,375 three-block binary boxes tested the swap and local-max product bounds; 4,939 nonempty target subsets of small boxes checked the unordered-record inequality, and 29 odd-prime Sidon examples checked the block construction.
