# 12, 20, 28: aliquot excess and the zero-or-two law for Moore caps

**2026-12-01.** Builds on the [28-center distance and residual-leaf test](../perfect28_moore_center_distances_20261201/README.md), the [shifted fixed point at 20](../aliquot_isogeny_divisor_faces_20261201/README.md), and the [22-edge square-sum birth at 20](../aliquot_square_sum_birth_coincidences_20261130/README.md). The degree-57 results are necessary properties of a hypothetical Moore graph, with no symmetry or chart assumption. In particular a 56-cap need not be assumed to extend. The new theorem says exactly what happens **if even one** admissible new center exists.

## 1. Any 57-cap completes. A 56-cap has zero or two extensions.

Call an independent set \(U\) a cap if every vertex has at most two neighbors in \(U\). In an odd-degree diameter-two Moore graph of degree \(d\), write \(E(U)=A1_U\) over \(\mathbb F_2\), the XOR of the open neighborhoods. As pair incidences are all at distinct midpoints and the cap is independent,
\[
 \mathrm{wt}(E(U))=|U|(d+1-|U|).
\]
Equivalently each cap center has \(d+1-|U|\) private neighbors, the vertices that see just that center in \(U\).

Recall two [minimum-shell facts](../moore57_branch_rank_and_binary_code_20261201/README.md): every nonzero kernel word has weight at least \(d+1\); the image words of weight \(d\) are precisely the \(d^2+1\) distinct open neighborhoods. Both follow from \(\sum\binom{|N(v)\cap U|}{2}=\binom{|U|}{2}-e(U)\) and parity. For the second assertion an image word of odd weight \(d\) makes inside multiplicities even and outside ones odd. There are \((d-1)/2\) surplus pairs of incidences above this parity baseline. Equality in the pair count forces all surplus into one outside vertex, whose neighborhood is exactly the word.

Take a \(d\)-cap \(U\). Its image has weight \(d\), so \(E(U)=N(x)\) for a unique \(x\). The zero-syndrome set \(U\triangle\{x\}\) cannot have size \(d-1\), by the kernel bound; hence \(x\notin U\). It is a weight-\((d+1)\) kernel word. Equality in the kernel bound means it is independent and all neighborhood multiplicities are 0 or 2. Thus **every \(d\)-cap uniquely extends** to a \((d+1)\)-cap.

At \(d=57\), any 56-cap with a single admissible new vertex \(x\) now has an automatic second vertex \(y\), by applying the preceding assertion to \(U\cup\{x\}\). Since the [residual-leaf argument](../perfect28_moore_center_distances_20261201/README.md) bounds the number of admissible vertices by two, there are exactly two, not one. Moreover, they have the same sole neighbor in the residual graph. In the old classification the other logical cases (one leaf, two adjacent leaves, or two leaves sharing only a private neighbor) are therefore excluded in an actual degree-57 Moore graph. A putative counterexample to full Hoffman–Singleton-style rigidity is precisely a **maximal 56-cap with no residual leaf**. There are no maximal 57-caps.

This gives a constructive shorter inverse. Scan for just **one** leaf \(x\) in the 56-cap residual graph. XOR its neighborhood with \(E(U)\); the result is the open neighborhood of the forced partner \(y\). There is no candidate pair to try. In particular with \(A_{58}\) denoting the number of weight-58 kernel words, the number of 57-caps is \(58A_{58}\), and the number of nonmaximal 56-caps is \(1653A_{58}\).

## 2. A small-model criterion that can be asked at 57

For a 56-cap \(U\) in the degree-57 problem, \(E(U)\) has weight 112. Such a cap is extendible exactly when its output is the XOR of **two** open neighborhoods. In the forward direction, both added centers cancel its syndrome. In the reverse direction, \(A1_U=A(e_x+e_y)\) implies that \(U\triangle\{x,y\}\) is a nonzero kernel word. The bound 58 forces \(x,y\) both outside \(U\) and the minimum-shell description gives the full cap. The neighborhood pair has to be nonadjacent, since \(2\cdot57=114\) for disjoint neighborhoods and weight 112 needs the unique overlap. This is also equivalent to at least one vertex seeing 56 points of the output: if it does, XOR its neighborhood to get an image word of weight 57 and use the minimum-shell theorem. A weight-112 word not made by a pair has every neighborhood overlap at most 55.

In Hoffman–Singleton, the replay enumerates the entire rank-22 binary image and finds **1,050 words of weight 12**. There are \(50\cdot42/2=1050\) nonadjacent pairs, all giving distinct XOR words (the kernel has no nonzero word of weight at most four). Thus the corresponding shell is exhausted by pairs. This provides an independent explanation of the earlier exhaustive cap result. It also verifies the complete cap counts at sizes \(6,7,8\): \(21{,}000,6{,}000,750\).

The degree-57 analog is exact as a target: it has **5,187,000** distinct weight-112 pair outputs, one for each nonadjacent pair. Proving that these exhaust the 112 shell would suffice to prove every 56-cap extends. The weaker necessary-and-sufficient target only concerns weight-112 words having a 56-cap representative, so a new weight-112 word on its own would not disprove the rigidity. Neither shell exhaustion nor a leafless 56-cap has been established at degree 57.

## 3. What changes at 12, 20, and 28

For \(n=4p\) with \(p\) odd prime, the aliquot sum is \(s(n)=3p+7\). The three values \(12,20,28\) have aliquot sums \(16,22,28\) and excesses \(4,2,0\). The middle entry is the repo's shifted fixed point (\(s(20)=20+2\)); the last is the genuinely perfect number. When \(n\) is the size of **each** of two disjoint center sets and their union is an independent cap, their total size is \(w=2n=8p\) and their degree-57 private-neighbor budget per center is
\[
 c=58-w=2+8(s(n)-n).
\]
Thus the aliquot excess gives the following exact port counts, not a surrogate for the Moore equation:

| Size of each half \(n\) | Aliquot excess | Cap union \(w\) | Private choices per center \(c\) | XOR output weight \(wc\) | Upper bound on vertices that can be added |
|---:|---:|---:|---:|---:|---:|
| 12 | 4 | 24 | 34 | 816 | 1156 |
| 20 | 2 | 40 | 18 | 720 | 31 |
| 28 | 0 | 56 | 2 | 112 | 2 (in fact 0 or 2) |

To see the last column without guessing an extension, an admissible extra vertex is nonadjacent to the cap and avoids all cap midpoints, so it chooses exactly one private neighbor for each of the \(w\) centers. Two candidate words agree in at most one coordinate, by unique common neighbors. Projection onto any two positions is therefore injective, giving \(c^2\). For \(L\) candidates, in each position the number of agreeing pairs is at least \(L(L-c)/(2c)\) by Cauchy–Schwarz on the \(c\) symbol frequencies. Sum over \(w\) positions and use at most one agreement per pair. For \(w>c\) this gives \(L\le\lfloor c(w-1)/(w-c)\rfloor\). The new minimum-shell inverse is what upgrades the final 2-bound to a yes/no pair law. The arithmetic link does not assert that unions of any of these sizes exist in degree 57.

Run `node replay.js` for the Aliquot table, the full small-code weight-12 census, and the nested cap census. Compare [the rooted Moore matching problem](https://arxiv.org/abs/2610.04815). The next useful search is not for an isolated first extension (that cannot stop there), but for evidence excluding **zero** extension, for example by proving the required weight-112 shell statement on the cap-derived outputs.
