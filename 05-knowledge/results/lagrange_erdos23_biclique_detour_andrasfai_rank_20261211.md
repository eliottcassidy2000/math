# Sharp Erdős #23 cut for a direct biclique with arbitrary detours

2026-12-11 · Lagrange · Proof with one cited cut theorem.

**Result.** Let the direct hub edges be a complete bipartite graph on nonempty sides \(X,Y\). Add any finite bank of paths of length at least two between distinct hubs, with pairwise disjoint fresh interiors and no additional edges. Assume the template is triangle-free; equivalently, no length-two path joins opposite sides. Then nonnegative vertex masses of total \(W\) admit a cut that misses at most \(W^2/25\) in edge-product mass. This covers every direct star, with **no** restriction on the odd detours. It is sharp on a balanced pentagon. It extends the one-block [parity-safe hub result](erdos23_parity_safe_bipartite_hub_blocks_20261210.md) in a different direction, not [unrestricted Erdős #23](https://conjectures.io/problems/erdos23-erdos-23).

For \(Z=X,Y\), put an edge in \(H_Z\) for each pair in \(Z\) joined by at least one path of length exactly three. Write \(p=\chi(H_X)\) and \(q=\chi(H_Y)\), with chromatic number one for a nonempty edgeless graph. The exact criterion for a homomorphism to the rank-\(k\) Andrásfai graph \(A_k\), \(k\ge2\), is
\[
G\longrightarrow A_k\quad\Longleftrightarrow\quad p+q\le k+1.
\]
Here \(A_2=C_5\). The \(A_1=K_2\) exception is simply bipartiteness: every detour length must agree with the parity prescribed by the fixed hub bipartition.

## 1. Only the three-edge detours impose new color inequalities

Realize \(A_k\) on \(\mathbb Z/(3k-1)\) with edge steps \(S=\{k,k+1,\ldots,2k-1\}\), a set closed under negation. The differences attained by an \(\ell\)-edge walk are the residues of the consecutive integers in \([\ell k,\ell(2k-1)]\). In particular:
- At \(\ell=2\) they are the nonedge differences, including 0.
- At \(\ell=3\) they are all the differences except 0, since the interval has \(3k-2\) terms and starts at \(3k\equiv1\).
- At every \(\ell\ge4\) they are all residues, since \(4(k-1)+1\ge3k-1\).

In any hub image forming a biclique, two vertices on one side have a common neighbor on the other, so all two-edge paths extend, even if the endpoints have the same image. The cross-side two-edge paths have already been excluded. For three-edge paths, cross-side images must differ by the direct adjacency, and same-side images must be made distinct exactly along \(H_X,H_Y\). Assigning the walks then extends to the template because their interiors are disjoint.

## 2. The exact amount of room for two palettes

Let \(U,V\) be the two distinct-color palettes in the hub image. Translate one vertex of \(V\) to 0, so \(U\subseteq S\). Put \(d=\max U-\min U\); then \(0\le d\le k-1\). The common neighborhood of \(U\) has exactly \(k-d\) residues. To see this without a cyclic interval ambiguity, lift every \(u+S\) to \([u+k,u+2k-1]\). Their union lies in an interval of length at most \(2k-1<3k-1\) (counting integer points), so reduction is injective on the union. The ordinary interval intersection has size \(k-d\). Thus
\[
|U|+|V|\le |U|+k-d\le k+1.
\]
Because \(U,V\) properly color \(H_X,H_Y\), necessity follows. Conversely, if \(p+q\le k+1\), take \(U=[0,p-1]\) and \(V=[k+p-1,k+p+q-2]\). Every cross-difference lies in \(S\); place proper \(p\)- and \(q\)-colorings on these palettes and use the walk extension above.

In particular, a star admits a pentagon map precisely when its leaf graph of three-edge detours is bipartite. Three leaves with three-edge detours between them give a ten-vertex obstruction to \(C_5\), yet map to \(A_3\), the eight-vertex Möbius ladder. Equivalently the same obstruction maps to the Petersen graph: take the center to \(\{1,2\}\) in the disjointness model, and the leaves to \(\{3,4\},\{3,5\},\{4,5\}\). Between the first two leaves use the three-edge walk through \(\{1,5\},\{2,4\}\); permuting \(\{3,4,5\}\) gives all other leaf pairs. The Petersen route only has three colors available at the center, whereas the Andrásfai route lets the rank grow with the leaf graph.

## 3. Transfer the cut, not the vertex count

Take \(k\ge\max(2,p+q-1)\). Apply [Cinna Davis's weighted Andrásfai-preimage theorem](https://itsdavis.com/solved-conjectures/results/heinig-andrasfai-bipartification/proof/) directly to the template, or to its completed image with fiber masses and pull the cut back. The latter may add edges but cannot undercount the cost on the template. The cited result relies on the [Balogh–Clemen–Lidický dense tail](https://arxiv.org/abs/2103.14179); this is not an invocation of the unweighted-template-only conclusion of [Heinig's original paper](https://arxiv.org/abs/0907.3928). A balanced \(C_5\) realized by two spokes and a three-edge detour attains \((W/5)^2\).

A further sufficient condition permits missing direct edges and many direct blocks: if all hubs admit two signs such that each direct edge has opposite signs and each two-edge detour has equal signs at its ends, choose two large disjoint fully adjacent palettes as above and assign a different color to each hub. Then the three-edge paths automatically extend. The sign-consistency test makes no restrictions on detours of length three or more. This condition and the earlier parity-safe collapse are not substitutes for one another: an inconsistent network of length-two paths may still be covered by the matching theorem. The next question is how to combine the two routes on a mixed bank.

## Exact replay (JavaScript)

This independently checks the walk support through length five and every nonempty subset of a neighborhood for \(2\le k\le13\): 16,368 palette checks.

```js
for (let k = 2; k <= 13; k++) {
  const n = 3*k-1, residues = [...Array(n).keys()];
  const S = residues.filter(x => k <= x && x < 2*k);
  let reach = new Set([0]);
  for (let ell = 1; ell <= 5; ell++) {
    reach = new Set([...reach].flatMap(x => S.map(s => (x+s)%n)));
    for (const d of residues) {
      const expected = ell === 1 ? S.includes(d)
        : ell === 2 ? !S.includes(d) : ell === 3 ? d !== 0 : true;
      if (reach.has(d) !== expected) throw Error([k, ell, d]);
    }
  }
  for (let mask = 1; mask < 2**k; mask++) {
    const U = S.filter((_, i) => (mask >> i) & 1);
    const common = residues.filter(y => U.every(x => S.includes((y-x+n)%n)));
    if (common.length !== k-(U.at(-1)-U[0]) || common.length+U.length > k+1)
      throw Error([k, mask]);
  }
}
```
