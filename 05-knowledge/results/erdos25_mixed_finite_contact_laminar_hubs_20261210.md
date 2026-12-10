# Erdős #25: mix finite-contact hubs and recurrent laminar hubs

2026-12-10. Combine [Shannon's locally finite tag cover](https://github.com/eliottcassidy2000/math/commit/d39cf1a943d5b50abb5c88f48305e4eef301d6d8) with the [laminar stop argument](erdos25_laminar_multihub_stop_20261210.md) and [Gauss's localization](https://github.com/eliottcassidy2000/math/commit/f03d7f34c5b8586d5a43436790440b3f85ba446f). Their hypotheses can be imposed on **different hub coordinates**, even when neither hypothesis holds on the whole hub space.

Consider the [activated congruence problem](https://conjectures.io/problems/erdos25-erdos-25), with one residue per full modulus and activation only at \(n\ge m\). Partition the finite set of hubs as \(H=F\sqcup R\). Suppose:
 
1. The residual supports \(S\) of size at least two satisfy \(\sum_S\prod_{p\in S}(p-1)^{-1}<\infty\) (in particular, bounded support incidence suffices). As usual, pure hub terms and higher powers of a single residual prime have finite reciprocal weight.
2. At each hub in \(F\), Haar-almost every address matches only finitely many **distinct** tags.
3. For each depth cutoff \(L\) on the \(F\)-coordinates, and each cell of the resulting finite \(F\)-partition, keep the compatible prime-petal rules with \(F\)-depths \(\le L\). For Haar-almost every \(R\)-address there is a clopen neighborhood on which the **induced** \(R\)-cylinders split into finitely many laminar families (intersecting tags of the same family are nested). The neighborhood and number of colors may depend on the address and the \(F\)-cell.

Then the activated union has natural density equal to its unactivated Haar measure. There are no bounds on multiplicity or recurrence in \(R\). The unrestricted problem remains open.

## Truncate only the finite-contact coordinates

For each \(p\in F\), the union of its tags of depth \(>L\) has Haar mass tending to zero. Its inclusion-maximal cylinders are disjoint and cover it. A discarded rule that hits \(n\) also hits one of these cylinders with its own modulus as activation boundary, since that modulus divides the rule's modulus. A cylinder of modulus \(d\), activated for \(n\ge d\), hits at most \(X/d\) integers up to \(X\). Thus the sum of these Haar masses controls **natural upper-density loss**, uniformly in \(X\), as well as the lost Haar measure. First remove the nonprime-petal terms by the absolutely convergent sum as in the cited notes, to reinsert by finite approximation at the end.

## Induce on an actual clopen hub cell, without moving the lower boundary

Fix the cutoff, a cell at the \(F\)-coordinates, and one good \(R\)-neighborhood. Refine it to a cylinder if necessary by intersecting each tag with a smaller cylinder. Call the combined hub cell \(C\), of modulus \(D\). For a rule intersecting \(C\), the induced modulus \(m'\) satisfies \(m'\mid Dm\). A hit by the original rule therefore satisfies \(n\ge m'/D\). Use that **relaxed boundary** for upper covers only; finite original rules, with their original activation, will provide the lower covers.

In one laminar family and for one petal prime and residue, retain the maximal induced tags. Containment here is on the actual cylinder; their induced hub moduli divide those of contained tags. Thus replacing contained rules by the maximal ones with relaxed boundaries preserves the Haar union and overcovers the actual events. This argument deliberately does **not** compare the original full activation moduli of two intersected tags.

Now stop in each color when the cumulative \(\sum 1/q\) first exceeds \(T\), exactly as in the laminar stop argument. The stopped hub cells are disjoint within that color, and replacing a stopped branch by its cylinder with relaxed activation overcovers it. The light rules have total reciprocal induced mass at most \(T\) per color, by integration against hub Haar measure. Stop cylinders have sum of reciprocal moduli at most 1 per color. For a relaxed rule of modulus \(m'\), the count is at most \((D+1)X/m'\), since only \(m'\le DX\) can activate. Thus both parts of the upper cover converge under finite periodic approximation.

Conditioned on an \(R\)-address, in each color there is at most one retained rule for any given petal prime and residue. Divergence of one color's cumulative weight forces conditional coverage one, using independence across petal primes. Hence the excess Haar mass of the finitely many stopped covers tends to zero as \(T\to\infty\). Finite original rules show the matching lower bound. This proves the claim on \(C\); finite clopen unions of the good neighborhoods exhaust Haar-almost all of each fixed \(F\)-cell. Finally let \(L\to\infty\) and restore the summable terms.

## An example outside both standalone conditions

Take \(F=\{2\}\), \(R=\{3,5\}\). In \(\mathbb Z_2\) choose a dense open set \(O\) of Haar measure less than \(1/2\) (cover a countable dense set by cylinders of summable total lengths), with maximal disjoint cylinders \(C_1,C_2,\ldots\). Over \(C_j\), put one prime-petal rule on every cell of the \((3,5)\)-adic partition for each depth pair \((b,j-b)\), \(0\le b\le j\). Use a different off-hub prime for each such rule. Independently add rules at depth \((s,s)\), \(s\ge1\), on every cell of the corresponding partition, with no \(2\)-tag and with further distinct primes.

Every address matches infinitely many distinct tags in \(R\), so the all-hub finite-contact theorem does not apply. At a \(2\)-adic address outside \(O\), every neighborhood meets infinitely many \(C_j\) of unbounded index (otherwise their finite closed union could not be dense there). Consequently every full hub neighborhood above that address meets depth antichains of arbitrarily large size. This is a positive-measure failure of the all-hub local-width hypothesis. But any \(2\)-depth truncation leaves only finitely many \(C_j\); their finitely many \(R\)-depth pairs plus the diagonal chain satisfy the mixed hypothesis. The proof does not require the private prime reciprocals in the example to be summable: the primes can be assigned in increasing order to the countably many rules, with all odd nonhub primes used.
