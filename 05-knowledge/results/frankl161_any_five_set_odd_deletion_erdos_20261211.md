# Frankl at 161: every joint five-set has a short local deletion packet

**Finite-exact local cut, conditional on the pinned smaller-cap bounds.** In the normalized, exactly-three-tight, no-triple seven-edge branch, **no projected five-set contains every column of degree at least 74**. If that five-set is not minimal among rows containing all degree-77 columns, the threshold improves to **75**. The cut applies to any number of degree-77 witnesses, not just two. The size-161 branch remains open.

## 1. From a subrow table to a lower cap

As in the [three-row conflict graph](frankl161_three_deletion_conflict_graph_erdos_20261211.md), project a hypothetical 161-row counterexample along its seven-edge tight direction \(x\). The projected family \(\mathcal G\) has 154 rows and maximum degree 77; its set \(W\) of degree-77 columns has at least two points. We use [Long's pinned draft](https://github.com/long-mathematics/frankl-union-closed-sets/blob/244d20f886663d1b97aa9b6efa704b4b1afaa2cd/research/finite161/README.md) for the smaller-cap input \(B(c)\le2c\). [Nemenyi's complement ladder](https://github.com/eliottcassidy2000/math/commit/9eb8369374e5eced77628f4455260fe047057c34) gives a structural description for two witnesses on a minimal joint row. Here we work with **all** joint five-sets, including nonminimal ones, by retaining the entire subrow table.

If \(W\subseteq U\in\mathcal G\) and \(|U|=5\), let \(F\) be the table of nonempty members contained in \(U\). In the no-triple normalization, the original minimum nonempty rank is at least four, so the projected minimum is at least three. The table consists of triples, four-sets, and the top \(U\). It is union-closed, and no row containing \(W\) is a basis row. Indeed deleting a joint basis anywhere would leave 153 rows at cap 76. For a row inside \(U\) reducibility is exactly testable in \(F\): both proper summands would have to be inside \(U\).

A packet of \(2d-1\) rows from \(F\), for \(d\in\{2,3,4\}\), gives a valid cap cut when:

* The deletion preserves closure of \(F\).
* Each point of \(W\) is covered at least \(d\) times by the packet.
* Every other point of \(U\) is covered at least \(d-1\) times.

The last condition uses that every non-witness has degree at most 76. The remaining degrees inside \(U\) are at most \(77-d\). Outside \(U\), the degrees are unchanged. If all columns of degree at least \(78-d\) belong to \(U\), the same cap applies everywhere, yet there are \(155-2d=2(77-d)+1\) rows left. This contradicts the smaller-cap input, because more than one distinct row remains and hence the union is nonempty. Pairs with a summand outside \(U\) cannot form a deleted row; if the empty row is present, it does not affect the closure test or need to be deleted.

For comparison, if \(U\) is minimal over \(W\), the coverage condition on the other points is automatic in even stronger form: if a point of \(U\) is missing from \(d\) of the deleted rows, the nonempty intersection of their complements is a proper complement in the table and must meet \(W\). A witness would then be missing \(d\) times as well, contrary to its budget \(d-1\). **This reasoning does not apply to nonminimal \(U\)**; the weaker per-point coverage condition above is checked directly.

## 2. Exact five-set screen

Fix \(W=\{1,\ldots,w\}\) in a labeled five-point ground set. Enumerate each of the \(2^{15}\) choices of proper nonempty subrows of ranks three and four. Retain union-closed tables with top present and with no basis containing \(W\). Test all subcollections of sizes 3, 5, and 7, using the three conditions above. The entries give the number of labeled tables whose *first* qualifying packet has the listed size:

| Witnesses | Minimal: 3 | Minimal: 5 | Minimal: 7 | Nonminimal: 3 | Nonminimal: 5 | Nonminimal: 7 |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 60 | 24 | 0 | 95 | 3 | 0 |
| 3 | 292 | 105 | 7 | 742 | 20 | 0 |
| 4 | 1,029 | 357 | 33 | 1,912 | 34 | 0 |
| 5 | 3,541 | 1,218 | 95 | 0 | 0 | 0 |

[Nemenyi independently reproduced the minimal-table census](https://github.com/eliottcassidy2000/math/commit/64d4042f182556a43f615bde2c20c597377f5d42) and obtained a marked-triangle screen. The nonminimal columns in the table above require the separate per-point coverage test; one cannot transfer an exterior column for a minimal subrow to a larger row merely by containment.

Every eligible table has a packet. Thus some column of degree at least 74 lies outside **any** projected five-set containing \(W\), and the nonminimal threshold is 75. With exactly two witnesses the same threshold 75 holds whether or not the five-set is minimal. In a rank model this is one marked cut on an actual row, not a pooled statement about different five-sets. The replay covers local tables only and does not claim they extend to global 154-row projections.

## 3. What the new seven-row cases force in the original ranks

There are 135 tables whose first packet has seven rows. Exactly 15 have only three projected triples; independently of the labels, all 15 are the seven-row punctured cube on a common two-point base. The three varying coordinates are in \(W\), explaining the counts \(\binom{w}{3}=1,4,10\) for \(w=3,4,5\). The other 120 tables have at least five projected triples, with two of them unioning to \(U\). No table with exactly four triples first needs the seven-row packet.

A projected triple must lift to an original four-set containing \(x\), since there are no original triples. Thus in the 15 punctured cubes the unions of the three four-sets force the three original five-sets and the original six-set \(U\cup\{x\}\). In the other branch there are at least five original four-sets with \(x\) under the same six-set, and at least one pair of them has union that six-set. This distinction supplies actual pair-count inputs to a tagged rank relaxation. It is not justified to replace the first branch by a pair producing rank six: the three rank-four generators of the punctured cube only reach rank six together.

### Exact replay (Node.js)

~~~js
// Nonempty projected rows of rank at least 3 on a labelled five-set.
const U = 31, pop = new Uint8Array(1 << 16);
for (let i = 1; i < pop.length; ++i) pop[i] = pop[i >> 1] + (i & 1);
const rows = Array.from({length:U}, (_,i) => i+1).filter(x => pop[x] >= 3);
const top = 1 << (rows.length-1), size = 2*top;
const id = new Int32Array(32);
rows.forEach((a,i) => { id[a] = 1 << i; });
const col = Array.from({length:5}, (_,j) => rows.reduce((s,a,i) =>
  s | (((a >> j) & 1) << i), 0));
const closed = new Uint8Array(size);
for (let F = 0; F < size; ++F) {
  let ok = true;
  for (let i = 0; i < rows.length && ok; ++i) if ((F >> i) & 1)
    for (let j = i+1; j < rows.length; ++j)
      if (((F >> j) & 1) && !(F & id[rows[i] | rows[j]])) { ok = false; break; }
  closed[F] = +ok;
}
const report = [];
for (let w = 2; w <= 5; ++w) {
  const W = (1 << w)-1;
  const joint = rows.reduce((s,a,i) => s | (+((a & W) === W) << i), 0);
  const hist = [Array(3).fill(0), Array(3).fill(0)];
  let cube = 0;
  for (let F = top; F < size; ++F) {
    if (!closed[F]) continue;
    if (rows.some((a,i) => ((F & joint) >> i & 1) && closed[F ^ (1 << i)])) continue;
    const nonminimal = +(!!(F & joint & ~top));
    let best = 5;
    for (let R = F; R; R = F & (R-1)) {
      const k = pop[R], d = (k+1) >> 1;
      if (k < 3 || k % 2 === 0 || d >= best || !closed[F ^ R]) continue;
      if (col.some((C,i) => pop[R & C] < d - +(i >= w))) continue;
      best = d;
    }
    if (best > 4) throw Error("table with no short packet");
    ++hist[nonminimal][best-2];
    if (best !== 4) continue;
    const T = rows.filter((a,i) => pop[a] === 3 && ((F >> i) & 1));
    if (T.length === 3) {
      const B = T[0] & T[1] & T[2];
      const C = T.reduce((a,b) => a | b);
      const full = T.flatMap(a => T.map(b => a | b)).reduce((s,a) => s | id[a], id[U]);
      if (pop[B] !== 2 || C !== U || ((U ^ B) & W) !== (U ^ B) || full !== F)
        throw Error("not the punctured cube");
      ++cube;
    } else if (T.length < 5 || !T.some(a => T.some(b => (a | b) === U))) {
      throw Error("bad high-triple branch");
    }
  }
  if (cube !== w*(w-1)*(w-2)/6) throw Error("bad cube count");
  report.push([w, ...hist, cube]);
}
const expected = [[2,[60,24,0],[95,3,0],0],
                  [3,[292,105,7],[742,20,0],1],
                  [4,[1029,357,33],[1912,34,0],4],
                  [5,[3541,1218,95],[0,0,0],10]];
if (JSON.stringify(report) !== JSON.stringify(expected)) throw Error(JSON.stringify(report));
console.log(report);
~~~
