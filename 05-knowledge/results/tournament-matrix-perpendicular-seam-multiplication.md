# Tournament tiling multiplication across the two diagonals

Here is a literal codec and a sharp product test for the ordinary and perpendicular diagonal. Fix labels and a Hamilton scaffold throughout; no claim is made after forgetting the labels or quotienting by tournament isomorphism.

## Literal free tiles

A size-m tournament on a fixed directed Hamilton scaffold has one free bit for each nonconsecutive pair of positions. In two size-(n+1) tilings, for i<j place A_ij and A_ji on the respective tile with endpoints (i,j+1). Every nonconsecutive pair occurs once, so these are exactly the off-diagonal bits. For two size-(n+2) tilings instead use endpoints (i,j+2) for i≤j. Again every free tile occurs once in each tiling. Now the shared entries A_ii occupy precisely the length-two arcs (i,i+2), and the two tilings must agree there. This recovers n² independent bits rather than turning both input triangles into one arbitrary oriented graph.

This uses the Hamilton-scaffold convention of the [Mode B tilings](https://github.com/eliottcassidy2000/math/blob/2bbf803ab0d6b34de7174dab55843f682e391192/01-canon/theorems/THM-291-mode-b-multilinear-recursion.md). The [marked-apex codec](https://github.com/eliottcassidy2000/math/blob/8d0c48d3c0f8a0bad44f3101a2005dc265421d74/05-knowledge/results/gauss_zeckendorf89_tournament_two_tilings_gilbreath_finite_carry_20261212.md) is an alternate placement of the same shared bits, not an identification of their tournament observables.

Let R reverse the n port labels, with partner r(i)=n+1−i. The perpendicular convention is to apply the codec to A'=AR, so its shared length-two arcs now store A_(i,r(i)). This is column registration, not a simultaneous relabeling of rows and columns.

## Multiplication and junction matching

Decode each pair of tilings as a directed bipartite relation with marked input and output ports. For ordinary products the middle ports are matched by identity. For perpendicular tiles A'=AR and B'=BR, the correct perpendicular answer is A' R B'=ABR. The inserted R is a perfect matching identifying the reflected middle index. A product over the integers counts the corresponding two-step paths, and over F₂ counts them modulo two. These are paths in the decoded, layered relation, not walks claimed to lie in either tournament alone.

The general formula is the same for arbitrary independent row/column frames. If A'=UAV^(-1) and B'=WBX^(-1), glue by V W^(-1) to obtain UABX^(-1). In a closed chain of junctions, relabeling intermediate ports does not remove the conjugacy class of the product of the junction permutations. Thus a reflection can be moved through the seam but cannot be deleted from a closed marked comparison with nontrivial return.

## Exact cost of forgetting the reversal

Select one representative i of each nonfixed pair {i,r(i)}; put its column e_i−e_(r(i)) in Z and let a=floor(n/2). There is an identity over **every** field:
```
I−R = Z Zᵀ,
AB−ARB = (AZ)(ZᵀB).
```
The discrepancy has rank at most a, and a is the exact least worst-case number of intermediate channels. Geometrically the union of the ordinary and reversed matchings decomposes into separate two-port squares and, when n is odd, one fixed port. Each square contributes the difference of the two possible through-paths, one rank-one channel. Over characteristic two this is still rank one per square even though (I−R)²=0; a decomposition into distinct eigenvalues would give the wrong answer there. For an arbitrary permutation junction P the corresponding rank is n minus the number of its cycles: on each cycle the incidence differences have one relation and no more over any field.

The rank bound is attained even when **both diagonals are zero in both binary factors**, for n≥4. There is a binary permutation matrix with that support: in the bipartite port graph deleting the two matchings leaves minimum degree at least n−2≥n/2, so Hall's condition holds (small sets have enough neighbors from one vertex; any set larger than n/2 meets the neighborhood of every opposite vertex). Take such invertible A and B. Then their product with I−R has rank a.

## Typical discrepancy on the erased input boards

Take A and B independently uniform over binary matrices with both diagonal matchings fixed to zero, and work over F₂. In AZ each column is the XOR of a pair of A columns. Its two rows from the same reversal pair are forced zero and every other entry is independent fair; the transpose statement holds for ZᵀB. For a one-coordinate nonzero dependency vector, the probability of vanishing is 2^(-(n−2)). For a dependency with at least two supported coordinates, each row has at least one eligible fair variable, so the probability is 2^(-n). A union bound on both factors therefore gives
```
Pr(rank(AB−ARB) = a) ≥ 1 − 2(2^a+3a−1)/2^n.
```
Indeed if both factors have rank a, the first is injective and the second surjective through the a-dimensional interface. Hence even deleting *both* seams from the input does not make their registrations agree under multiplication; it leaves a typically full-rank difference on the intervening square channels.

## Two flips: an alternating loop forces a permutation-only loss

Compare B with RBR, as when both a preceding and a following junction are reflected and the outer operators are identity. For arbitrary binary middle B the exact largest difference rank over any field is 2a. The upper bound follows from RBR−B=(R−I)BR+B(R−I). For equality use B on each reversal pair as the invertible binary block [[1,1],[0,1]], and as identity at any fixed center. The difference on a pair is [[0,−1],[1,0]], of rank two even in characteristic two.

If B is required to be a **permutation matrix**, the exact largest rank for even n is instead n−2. Indeed left multiply by B^(-1) and write B^(-1)RBR=QR, the product of two fixed-point-free matchings R and Q. Their union is a disjoint family of even alternating loops (a common matched edge counts as a doubled two-edge loop). A product QR moves by two steps on each loop, giving two cycles per loop, and rank(I−QR)=n−number of cycles. Choose Q so the union is a single loop to attain n−2. For odd n the two matchings each have one unmatched port. Choosing their union as one alternating path covering all n vertices makes QR an n-cycle: it traverses one parity of the path positions, then returns through the other parity. This attains n−1, already the arbitrary binary upper bound 2a. Thus the loop obstruction is exact for even-order permutation carriers and disappears either at a boundary port or when the middle relation can branch.

**Scope:** this is a dictionary for labelled tilings, directed path composition, and the cost of forgetting a matching. It does not assert that either matching descends to every unlabelled metagraph quotient or supplies a global Frobenius comparison.
