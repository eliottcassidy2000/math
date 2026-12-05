# Middle out: signed Collatz guards and AMM-style tournament forks

Use \(x=(H-21)/2\) as a scheduling coordinate, not an invariant of a mutation. The shortcut maps share \(x\mapsto x/2\) on even x and send odd x to \((3x\pm1)/2\). For a target y, the odd predecessor on the PLUS lane exists iff \(y\equiv-1\bmod3\), and on the MINUS lane iff \(y\equiv1\bmod3\), and is \((2y-\epsilon)/3\). Both lanes also have the even predecessor \(2y\). The signs are reversed in the normalized target residue because \(2\equiv-1\bmod3\); on the Hamiltonian height \(21+2y\) they are direct.

## Exact backward pruning for a prescribed template

Fix a shortcut parity template of length \(\ell\), with \(s\) odd slots, and allow a sign choice \(\epsilon_j=\pm1\) at each odd slot \(j\), numbered starting at zero. The affine map is
\[
2^\ell y=3^s x+\sum_{j\ {\rm odd\ slot}}\epsilon_j 2^j 3^{\,\#\text{odd slots after }j}.
\]
For two different sign assignments the rightmost differing odd slot contributes a nonzero unit times its power of 3 to the difference; the earlier differences are higher multiples of 3. Thus the \(2^s\) sign assignments give distinct backward guards among \(3^s\) target residues. Each admitted y determines **at most one whole sign word** for that template. When the resulting x is integral, the affine endpoint also certifies the forward parity guard: the expression has a unique solution for x modulo \(2^\ell\), and the prescribed parity template has exactly one such guard by induction. This is an exact arithmetic pruning rule, not evidence that a tournament realizes those branches.

## Condition before reading, the useful AMM move

[AMM problem 12592](https://sites.math.rutgers.edu/~zeilberg/EM26/AMM326.pdf#page=3) requires a chronological decision for biased coin flips. In the [repository solution](https://github.com/eliottcassidy2000/math/blob/main/06-writeups/amm12592-solution.tex), conditioning on a composition class makes permutations of bits equal-weight; a block swap or cyclic checksum then gives exact pairing. For a tournament proof, there is no prefix deadline. Condition first on the requested height and the marked core, and leave a pair of comparisons at \(01\) or \(10\). If the comparisons share a marked vertex with both bits read as wins, each word keeps its number of wins the same. This does not preserve H; it creates a controlled experiment in which H is the outcome to measure. The mixed correction in the full 00/01/10/11 switch cancels from the comparison of the two equal-weight siblings automatically.

## Literal fork and sharp small misses

For odd \(x=2m+1\) the arithmetic asks for a board at the center \(23+4m\) with replies \(23+6m\) and \(25+6m\). The marked seven-vertex center with row masks \( (2,40,3,21,7,93,31) \) has H=39 (x=9), and comparisons against vertices 5 and 6 are both losses from vertex 3. Flipping just 35 versus just 36 gives:
\[
\begin{array}{c|rrrr}
\text{word}&00&10&01&11\\\hline
H&39&49&47&47
\end{array}
\]
Thus the siblings 10 and 01 have equal win count at vertex 3 and are exactly \(3x+1\) and \(3x-1\) after taking the shortcut and undoing the offset. The mixed difference is \(-10\); with the second bit one the first bit can be left unread for the scalar 47, while with the second bit zero it changes H by ten. One reaches the center from the old 23 seed by a neutral flip to another 23 core, then adding a vertex with win mask 31 in its canonical row chart.

The strongest literal one-arc fork hypothesis already fails at the next small centers 27,31,35, even without a vertex cap or requiring that the two flips share an endpoint. The exact strong-core scan is given below, written (classes, classes with minus, with plus, with both):
- H=27 asks for 29,31: order 6 (2,2,0,0), order 7 (3,1,2,0).
- H=31 asks for 35,37: order 6 (2,0,2,0), order 7 (2,0,1,0).
- H=35 asks for 41,43: order 7 (2,2,0,0).
- H=39 asks for 47,49: order 7 (2,2,2,2); at least the displayed class exhibits the equal-composition requirement.

To make the negative cases all-order, use [Busch's minimum](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3): strong order eight already needs 45 paths. An internal flip in a multi-core board changes H by an even integer times the product of remaining component heights; for H=27 this leaves a factor 3, not allowed at 29 or 31. H=31 is prime and 35 is 5 times the unattainable 7, so they have a single nontrivial core. A cross-component flip with a nontrivial endpoint gives at least H gained paths by the [split-and-interleave injection](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/h23_three_tournament_moves_20261130/ARITHMETIC.md); it loses at most half the old paths by the [nonterminal endpoint bound](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-4876-deletion-and-flip-increments-of-the-hamiltonian-path-count-an-increment-of-two-forces-at-most-three-paths-the-increment-ladder-thm-013-for-all-orders-and-what-extension-spectra-forbid-for-chan-pak.md) in a strong component. If both endpoints are singleton, an adjacent pair simply swaps with no count change, while a nonadjacent pair loses none and gains at least H. None can attain the small increases asked for. Padding with singleton components cannot rescue the three forks.

## What a middle-out induction would actually require

The arithmetic target pairs \(23+6m,25+6m\) cover all sufficiently large odd nonmultiples of 3, and the nominal center \(23+4m\) is earlier when \(m>0\). By ordered joins with a directed triangle, these lanes plus the small bases and 63 would imply Chan–Pak. Thus an exact sufficient property is: whenever the center is attained, construct both targets by two-way seams, not necessarily one flip and not necessarily from one fixed center board. This deduction is strong induction, not a solution of the omitted property. The literal one-flip version is false as above.

For a concrete middle-out algorithm under bounds, enumerate a forward ball from a core and a backward ball from each proposed terminal family, adjusting the radii and the order of reading constraints. Their intersection must identify an actual labeled board or a class together with a transport of any protected roots and arcs; equality of scalar H does not certify a join. On the existing [exact return atlas](https://github.com/eliottcassidy2000/math/tree/80172b7269e6a9a710a9a82d8a684a0890466566/05-knowledge/results/chanpak_optimal_return_trees_around_21_20261205), target 27 has \(y=3\), so neither signed odd predecessor exists. The shared even prediction is 33; there is indeed a literal two-step \(23\to33\to27\), but it needs cap 33. Middle-out search also finds \(23\to29\to27\) at cap 29 and \(23\to25\to23^*\to27\) at the optimal cap 27. On the reflected side the even prediction for 15 is 9: \(19\to9\to15\) exists, but the optimal floor comes from the nonpredicted seam \(19\to11\to15\). Use the arithmetic to rank proposals, then let exact core-and-target matching decide them.
