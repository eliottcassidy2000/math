# The adaptive read-once width exponent is sharp at growing representation budgets

2026-12-11. Match [Shannon's adaptive read-once lower bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796992174865709) by an explicit deterministic fixed-order compiler. Fix integer base \(b\ge2\), let \(2\le R=R_n\) with \(F=\lfloor\log_2R\rfloor=o(n)\), and measure width as the maximum number of live states at any read count. There are integer sets in \([0,b^n)\) of size
\[
 |A|\ge b^{n/2}\exp(-O_b(F)),\qquad r_{A+A}(s)\le R
\]
accepted by a deterministic read-once program with \(\log W=O_b(n/F)\). Conversely in Shannon's adaptive nondeterministic model, any program for \(|A|\ge b^{n/2-o(n)}\) and the same representation cap has \(\log W=\Omega_b(n/F)\). Thus adaptation does not improve the memory exponent even when the allowed number of representations grows, throughout the subexponential regime. This is a restricted compiler theorem, not Erdős #40.

## A carry-free product of true Sidon blocks

Partition the \(n\) digits into \(F\) consecutive blocks with lengths \(\ell_j\in\{\lfloor n/F\rfloor,\lceil n/F\rceil\}\), and let \(B_j=b^{\ell_j}\). In the \(j\)th block choose an odd prime \(p_j\asymp\sqrt{B_j}\), small enough that \(2p_j^2<B_j/2\); Bertrand's postulate gives such primes for all sufficiently large \(\ell_j\) (choose a fixed interval in the allowable range with endpoint ratio at least two). Set
\[
 S_j=\{2p_j x+(x^2\bmod p_j): 0\le x<p_j\}.
\]
These are \(p_j\) distinct integers in \([0,B_j/2)\). A sum of two in this list determines the sum of the \(x\) coordinates and the sum of the two reduced squares: the latter is less than \(2p_j\), so division by \(2p_j\) is exact without a carry. Modulo \(p_j\) this gives the product of the two \(x\)'s (2 is invertible), and hence their unordered pair as the roots of one quadratic. Therefore the local ordered sum multiplicity is at most two.

Take all words whose block values are in the prescribed sets. The product has size \(\prod p_j\ge b^{n/2}c_b^F\) for a positive \(c_b\), and the integer addition of two such words never carries between blocks, since each block sum is strictly below \(B_j\). Any ordered representation of a given sum makes an independent choice in each block, so the maximum is at most \(2^F\le R\). To accept the words, use a digit trie for each block with at most \(p_j\) live prefixes at any depth, reject invalid prefixes, and return to a common state at a block boundary. Width is at most \(1+\max p_j\), giving the asserted upper bound, with a fixed query order.

## Matching lower exponent

Use Shannon's notation \(U=\lfloor\log_bR\rfloor=O_b(F+1)\). Choose \(K=\lceil C_b F\rceil\), where \(C_b>4\log(2b-1)/\log b\) is fixed. It is possible to cut at \(K-1\) balanced read depths since \(F=o(n)\) and \(U=o(n)\). His bound, using the common maximum width \(W\), gives
\[
 \log|A|\le (K-1)\log W+\tfrac12\log R
 +\tfrac12\log(2b-1)\,[F\lceil(n-U)/K\rceil+2U].
\]
The last two terms together are at most \(n\log b/8+O_b(F+1)\). For density \(b^{n/2-o(n)}\), the gap forces \(\log W\gg_b n/F\). The two directions therefore identify the actual storage cost of carrying the independent summand swaps in this model, not just a qualitative dependence on digit length.
