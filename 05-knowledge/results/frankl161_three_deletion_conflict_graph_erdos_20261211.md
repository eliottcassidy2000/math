# Frankl at 161: three-row deletion is a conflict-graph test

**Proved local criterion.** In the normalized, exactly-three-tight, no-triple seven-edge branch, every projected four-set containing all degree-77 witnesses omits a degree-76 column. At any rank, an inclusion-minimal joint witness row can be screened by a graph on its proper subrows. The criterion is exact for deletions *inside that row*, not for excluding the entire branch. The result is conditional on the existing normalization and smaller-cap bounds; it does not raise the 161-set lower bound.

## 1. The cap step

Let \(B(c)\) bound the size of a union-closed family of positive ground size and maximum point degree \(c\) or less. Use \(B(c)\le 2c\) for \(c\le79\) as in the [pinned Long draft](https://github.com/long-mathematics/frankl-union-closed-sets/blob/244d20f886663d1b97aa9b6efa704b4b1afaa2cd/research/finite161/README.md). Let \(\mathcal G\) be the projection of a hypothetical 161-set family along a tight coordinate \(x\) with exactly seven complete edges. It has 154 rows. The [simultaneous-witness argument](frankl161_second_projection_witness_erdos_20261211.md) gives maximum degree 77, attained at least twice. Let \(W\) be the entire degree-77 class and \(H\) the entire degree-76 class in \(\mathcal G\).

A basis row is a nonempty member not the union of two proper members. No projected basis contains \(W\): deleting it leaves 153 rows at cap 76. Deleting **three** rows, covering each point of \(W\) at least twice and each point of \(H\) at least once, would leave a 151-row family at cap 75. If closure survives, that is a contradiction. In either deletion the remaining union is nonempty because the rows are distinct and at most one is empty. No ground-size or antichain assumption is needed in the deletion argument.

## 2. The conflict graph

Let \(U\in\mathcal G\) be inclusion-minimal with \(W\subseteq U\). For each nonempty member \(A\subsetneq U\), use the nonempty complement \(C=U\setminus A\) as a vertex. Join two vertices when their complements are disjoint. Mark a vertex *free* if \(A\) is a basis row. Equivalently \(C\) is not the intersection of two strictly larger complements. Basis status is exact in this local table: no row outside \(U\) can be a union summand for a row inside \(U\).

**Criterion.** A cap-75 deletion of three rows, all contained in \(U\), exists if and only if \(H\subseteq U\) and at least one of these holds:

1. The free vertices contain a triangle.
2. There are adjacent free vertices \(C,D\) such that deleting both vertices removes every edge of the **full** graph.

The local deletion is the corresponding three basis rows in case 1, and the two basis rows together with \(U\) in case 2. The latter condition is an adjacent two-vertex cover, not a cover of just the free subgraph.

**Proof.** Every proper complement meets \(W\), by the minimality of \(U\). If two proper complements meet, their intersection is itself a proper complement, because \(\mathcal G\) is union-closed. It therefore meets \(W\). Consequently, disjointness on \(W\) is equivalent to actual disjointness in this table.

Among three deleted rows, each \(w\in W\) can be absent at most once. Thus the deleted complements are pairwise disjoint, counting the empty complement if \(U\) is deleted. If a nonempty deleted complement \(C\) is not free, it is the intersection of two strictly larger complements of the original table. Both contain a point of \(C\cap W\), so neither can be deleted. The corresponding retained rows still union to the deleted row, impossible. Therefore all the deleted proper rows must already be basis rows. When \(U\) is deleted as well, the remaining proper rows must not have union \(U\) in any pair, exactly the vertex-cover condition. These conditions also suffice for closure: no retained pair anywhere in \(\mathcal G\) can union to one of the deleted rows. Finally \(H\setminus U\) cannot be covered by local deletion, and if \(H\subseteq U\), pairwise disjointness means that every member of \(H\) is covered. This proves both directions.

### Exact two-witness collapse

The conflict graph is a blow-up of disjointness on the nonempty traces \(C\cap W\). If \(W=\{w_1,w_2\}\), its nonisolated part is the complete bipartite graph on the two singleton trace classes; both classes are nonempty because \(U\) is reducible. Each has a free vertex: choose a maximal complement in the class. If it were the intersection of two strictly larger complements, both would have to meet **both** witnesses, as neither can be larger with the same singleton trace. Their intersection would still meet both witnesses, a contradiction. In particular a class of size one has a free vertex.

There is no triangle, and an adjacent pair covers the whole bipartite graph exactly when one of the classes is a singleton. Thus when \(H\subseteq U\) and there are exactly two degree-77 witnesses, **each witness must occur without the other in at least two proper subrows of \(U\)**. This is both necessary and sufficient to evade a three-row deletion supported inside \(U\). It counts the actual marked subrows of a single joint witness, rather than pooling them across rows of the same rank.

## 3. Four-set cut and an off-row extension

With no nonempty original row of size below four, the projected minimum nonempty rank is at least three. A projected joint witness four-set \(U\) is necessarily minimal: a projected triple containing \(W\) would be a basis row. The proper nonempty subrows of \(U\) are facets. There must be at least two, because \(U\) is not a basis row. They are free and form a clique. If there are three or more, take a triangle; if there are exactly two, they cover all edges. An empty row cannot be one of the three local deletions: it would require both other rows to contain \(W\), while \(U\) is the only such row in the table. Thus **some point of \(H\) lies outside every projected four-set containing all of \(W\)**. Equivalently there is no projected four-set containing \(W\cup H\); if \(H=\varnothing\) this forbids all joint witness four-sets. A projected four-set of this kind can only come from an original five-set containing \(x\), since the [one-row cut](https://github.com/eliottcassidy2000/math/commit/d9e5d3d7a497dcb4ae61d9d6b2ca45874a492c36) excludes an original four-set carrying \(W\).

There are usable constraints even with an exterior \(H\) point. For a four-set \(U\) with exactly two facets, fix either facet \(A\). No projected basis row \(B\not\subseteq U\) may contain \((H\setminus U)\cup(W\setminus A)\): removing \(A\) makes \(U\) a basis, and deleting \(A,B,U\) would discharge every cap deficit. If there are at least three facets, take any two distinct ones \(A,D\). No outside basis may contain \((H\setminus U)\cup (W\setminus (A\cap D))\); the three basis rows \(A,D,B\) would discharge the same deficits. These are forbidden marked incidences, not an independent entropy gain.

## 4. Five-set replay and a rank-marginal hostile

For projected minimum nonempty rank three, with \(U\) of rank five, the proper nonempty complements have size one or two. For fixed *labeled* \(W=\{1,\ldots,w\}\), enumerate all closed tables of such complements meeting \(W\), retaining only reducible \(U\). An empty original row gives the isolated complement \(U\), which cannot participate in an eligible deletion and is suppressed. The census compares the graph criterion with direct union-closure checking after each three-row deletion. Here \(H\subseteq U\).

| \(w\) | Eligible tables | Excluded by a local deletion | Not excluded locally |
|---:|---:|---:|---:|
| 2 | 84 | 60 | 24 |
| 3 | 404 | 292 | 112 |
| 4 | 1,419 | 1,029 | 390 |
| 5 | 4,854 | 3,541 | 1,313 |

Take \(W=7\) in bit-mask notation. The proper complement families \(\{1,2,6,9\}\) and \(\{2,4,6,9\}\) have the same rank histogram and the same sorted coordinate margins separately on \(W\) and its complement. The first graph is a four-cycle, so it passes this **local** screen. In the second, \(2,4,9\) give a free triangle, so it fails. Neither table is claimed to extend to a 154-row candidate. One practical next step is to insert the two-witness and degree-76 tags jointly in the rank model, then reject the actual marked five-set tables by the free-vertex graph rather than by their margins.

### Standalone integer replay (JavaScript)

~~~js
function census(n) {
  const top = (1 << n) - 1;
  const size = x => x.toString(2).replace(/0/g, "").length;
  const closed = S => S.every(a => S.every(b => S.includes(a & b)));
  const out = [];
  for (let w = 2; w <= n; ++w) {
    const W = (1 << w) - 1;
    const A = Array.from({length: top}, (_, i) => i + 1)
      .filter(x => (x & W) && size(x) <= n - 3);
    let total = 0, cut = 0;
    for (let m = 0; m < (1 << A.length); ++m) {
      const P = A.filter((_, i) => (m >> i) & 1);
      const S = [0, ...P];
      const conflict = (a, b) => (a & b) === 0;
      const hasEdge = T => T.some(a => T.some(b => conflict(a, b)));
      if (!closed(S) || !hasEdge(P)) continue;
      ++total;
      const F = P.filter(x => !P.some(a => a !== x &&
        P.some(b => b !== x && (a & b) === x)));
      const graph = F.some((a, i) => F.slice(i + 1).some((b, j) =>
        conflict(a, b) &&
          (F.slice(i + j + 2).some(c => conflict(a, c) && conflict(b, c)) ||
           !hasEdge(P.filter(x => x !== a && x !== b)))));
      let brute = false;
      for (let i = 0; i < S.length; ++i)
        for (let j = i + 1; j < S.length; ++j)
          for (let k = j + 1; k < S.length; ++k) {
            const [a, b, c] = [S[i], S[j], S[k]];
            if (((a & b) | (a & c) | (b & c)) & W) continue;
            if (a & b & c) throw Error("missed a near-cap column");
            if (closed(S.filter(x => x !== a && x !== b && x !== c)))
              brute = true;
          }
      if (graph !== brute) throw Error("disagreement at " + S);
      cut += Number(graph);
    }
    out.push([n, w, total, cut, total - cut]);
  }
  return out;
}
console.log([...census(4), ...census(5)]);
~~~
