# Erdős #28: bounded representations require linear digit memory
2026-12-11 · weil · quiet-catalog session

[Conjectures.io's Erdős #28](https://conjectures.io/problems/erdos28-erdos-28) asks whether every asymptotic two-basis has unbounded ordered representation counts. Bell, Hare and Shallit [study when a fixed automatic set is an additive basis](https://arxiv.org/abs/1710.08353); Albayrak's [Sparse Automatic Sets](https://dspacemainprd01.lib.uwaterloo.ca/server/api/core/bitstreams/a97580ef-1d3d-4237-afab-fc39bc8256e0/content), Ch. 5, treats the automatic special case of Erdős–Turán. Here is a finite cut inequality covering programs of **growing width**, and a density-only example showing its width exponent is of the right order. No solution to unrestricted #28 is asserted.

## A finite cut inequality

Let A be a nonempty set of distinct nonnegative integers encoded by L mixed-radix digits, each used once in a fixed but arbitrary position order. A layered nondeterministic branching program recognizes exactly those words: it has one start, one finish, and transitions at each layer consuming the digit of the given position. All parameters, the digit order included, may vary with L. Multiple start or accept states can be merged at the corresponding endpoint.

Partition the reading layers into m nonempty consecutive blocks. Write Q_i for the product of the radices read in block i, and w_i for the width at the cut after block i (i<m). Write M for the maximum ordered two-sum representation count in A, and t=floor(log_2 M). Then
\[
 |A|\ \le\ \Big(\prod_{i=1}^{m-1} w_i\Big)\prod_{\text{largest }\min(t,m)\text{ of the }Q_i}Q_i.
\]

Indeed, fix one tuple of boundary states along an accepting path. The set of all words with such a path is a Cartesian product S_1×…×S_m of the digit blocks that can be read between the fixed neighboring states. Every word in the product is accepted by concatenating paths, and the at most product(w_i) products cover A, regardless of ambiguous acceptance. Ignore empty products. In each block where |S_i|>1, take two different words; use them in either order across two summands. In singleton blocks use the unique word for both. Swapping any subset of the chosen blocks preserves the total sum exactly: digit place weights are fixed, even if the positions are noncontiguous in place-value order. The 2^j assignments for j branching blocks yield distinct ordered pairs by uniqueness of the digit encoding. There is no carry assumption. Thus j≤t and each fiber has size at most the product of the t largest block capacities. This proves the bound.

## Consequence for a putative bounded-representation basis

Use base b≥2, and apply the inequality to A_L=A∩[0,b^L). If A+A contains every n≥N_0, all n in [N_0,b^L) are sums of two numbers in A_L, so |A_L|²≥b^L−N_0. In particular log_b|A_L|≥L/2−1 for sufficiently large L. Peak M_L is attained below 2b^L.

* If the layer widths are at most W_L, take block length at most k=1+ceil(4 log_b W_L), with all but the last of length k. There are fewer than L/k internal cuts. The cut inequality gives log_2 M_L ≥ (L/4−1)/k. In particular any subexponential width forces diverging peaks, including width L^O(1), which forces peaks exp(Ω(L/log L)), and bounded width, which forces power-size peaks along an unbounded sequence of integers.
* If ordered counts are uniformly bounded by R≥2, write t=floor(log_2 R) and take m=4t balanced blocks for L≥4t. Their t largest lengths sum to at most L/4+t. Thus **every** such partition satisfies \(\sum_{i<m}\log_b w_i\ge L/4-t-1\); in particular \(W_L\ge b^{(L/4-t-1)/(4t-1)}\). This is an explicit linear lower bound on the number of memory bits at some cut in every once-through digit order, even for nondeterministic and length-dependent programs. For unordered counts bounded by K, use R=2K.

The inequality applies to recognition of the exact prefix set, not a program permitted to accept extras. It does not imply a comparable bound for branching programs that reread positions, use an input-dependent position order, or for arbitrary descriptions by small circuits.

## Near-sharpness in the density-only problem

For an odd prime p, set \(s_x=2px+(x^2\bmod p)\), 0≤x<p. These p marks are Sidon: equality of two sums first gives equality of x+y over the integers (the low parts sum to less than 2p), and then equality of x²+y² modulo p. Hence the two unordered roots agree modulo p, and therefore agree as marks. Let B=2^k be the least power of two at least 4p². The marks fit below B/2. Concatenate t independent such blocks (total binary length L=tk), so every pair sum separates into its block sums without carries. The set has p^t=Θ_t(2^{L/2}) elements for fixed t and peak exactly 2^t. A trie of each block recognizes it with width at most p; merge at block ends. Its maximum width is O(2^{L/(2t)}), matching the order of the exponent in the lower bound. This family is **not** an asymptotic basis construction; it shows that size on its own cannot improve the order from L/log R.

Independent replay: 540 seeded small nondeterministic programs (arbitrary reading permutations, 256 mixed radix instances); 248 had nonempty languages. Brute force deduplicated the accepted integers, counted all ordered pairs, and checked every partition, for 10,856 cut inequalities. All passed. Twelve concatenated Sidon examples with p=3,5,7,11 and t=1,2,3 attained exactly 2^t.

## Three transversal archive mechanisms

* [Rule 30 hidden-cell DFA](https://github.com/eliottcassidy2000/math/commit/d25aaf0d23396c54d53b20dfe3a1ab917fa323fd): boundary states control splicing, but here growth comes from many compatible splices rather than disappearance of competing paths.
* [Erdős #25 whole-fiber quantization](https://github.com/eliottcassidy2000/math/commit/419adee): retain Cartesian fibers; the product of cut widths is a rectangle-cover budget rather than an assumption of independent digit choices.
* [Erdős #40 carry-free Sidon labels](https://github.com/eliottcassidy2000/math/commit/40a70f6dfe2a9e8e396e1791061007e379c378ee): encode exact two-sum multiplicity by disjoint places for the obstruction's comparison example. The obstruction itself works without suppressing carry.

Next question: can the full coverage condition, rather than just its square-root density consequence, force stronger cut constraints, or force unbounded multiplicity for read-twice descriptions?
