# Ten touched branches require 200 replacements in the Moore triple template

The [160-replacement theorem](https://github.com/eliottcassidy2000/math/commit/0e2c9a88) gives at least 165 on the ten-touched-branch rail. On that rail every source in fact costs at least 40, so the rail requires **at least 200 matching-edge replacements**. This leaves the 56-touched-branch rail and the combined bound unchanged. As before this is a constraint on a template for a hypothetical Moore-57 graph, not a nonexistence proof.

## 1. A common raw functional through incident cost 39

Use the exterior transport setup of the linked proof. Fix a source, let $N$ be its total moved-slot cost, and consider the nonzero raw functionals on its seven-dimensional reader, one per moved position. For each of the 47 untouched branches the exterior transported sum belongs to its reader. Any nonzero such map has rank one if $N\le39$, since its support is contained in at most $N$ slots and the two-word joint support is at least 44 by the linked proof. At least 30 slots are occupied on any nonzero reading, so at most $2(N-30)$ raw positions can be involved in collisions. In particular at least $60-N>N/2$ functionals are read separately and belong to that one input line. Every two nonzero readings therefore use the **same** line.

There are at least $47-\lfloor N/2\rfloor$ nonzero readings: choose a generic input and its overall sign so that there are at most $\lfloor N/2\rfloor$ negative slots. Each zero reading pairs one fixed positive slot with a negative slot in another table, and each partner can meet it only once, by no squares. Now if any raw functional were off the common line, it must meet **another off-line slot** in every nonzero reading, by reducing the transported functionals modulo the common line. There are at most $2(N-30)\le18$ off-line slots after inspecting any one nonzero reading. They cannot supply partners across at least 28 readings. Thus all raw functionals are parallel. As in the linked proof, every table discrepancy is then a product of disjoint swaps along one signed point-set difference of size $d$ on either side, $d\in\{1,2,3\}$. Costs per table are even, capped by 30, 8, 2 respectively. Normalize the evaluated raw entries to $\pm1$, balanced within each table.

## 2. Charge each opposing pair once across the whole exterior

Write the positive even costs as $r_j$, $m=\max r_j$, $S=\sum r_j^2$, and $k$ for the number of broken neighbors, $2\le k\le9$. By the fixed positive slot in the largest table, the number $a$ of nonzero rows is at least $47-N/2+m/2$. The sum $E$ of squared norms of all 47 exterior readings has a second lower bound in addition to $30a$:
\[
                  E\ \ge\ 47N-N^2/2+S/2.
\]
Indeed a squared reading norm equals $N$ plus twice the number of same-sign colliding unordered pairs, minus twice the opposite-sign pairs. Every fixed opposing pair in different tables collides at most once across all exterior rows, and there are only $(N^2-S)/4$ such pairs. This counts zero readings too.

The projection computation in the linked argument gives $\|\Pi z\|^2=dS/30$, where $z$ is the raw discrepancy. The exterior readings are exterior rows of $B\Pi z$ for true centered adjacency $B$. As $B^2+B=56I$ and $\Pi z$ is supported on just $k$ receiving branches, its total transport energy is at most $(56+k-1)dS/30$: the restriction of $B$ to those branches has norm at most $k-1$ because every off-diagonal block is a permutation restricted to centered slots. This is also an upper bound for $E$.

## 3. Integral norm and the last candidates

If a reader word has integer entries, its centered point coordinates $b_i$ are integers. Comparing triples with two elements in common shows that the differences $b_i-b_j$ are integers. The common fractional part is then killed by 3 (integral triple sums) and by 8 (centering); hence it is zero. The reader norm is $15\sum b_i^2$, so it is a multiple of 30, and exactly 30 only for a signed point pair. Two different signed point-pair words agree at no more than 15 nonzero positions. With one shared index the largest agreement occurs when its signs agree: 10 triples select that index and neither other index, and 5 select both other indices but not the shared one. Disjoint index pairs give 8 agreements; opposite signs on the same pair give zero.

For each remaining even $N=34,36,38$, the replay below checks all cost lists against the two energy lower bounds. Every survivor has $d=1$, and its largest table has at least 16 uncollided positions at any nonzero reading: at most $N-30$ positions from that table can be involved in collisions, one per distinct excess site. Hence wherever the reading has norm squared 30, it must equal the largest table's transported **full** signed point-pair word (it agrees in at least 16 nonzero positions). Fix one raw slot of a smaller table. At each such row it must meet a missing slot of the largest full word, or another small-table slot, since the nonmissing largest positions already carry their required value. There are at most $(30-m)+(N-m-1)$ possible mates and each can meet it only once. But energy gives at least $2(47-N/2+m/2)-\lfloor E_{\rm upper}/30\rfloor$ norm-30 rows: each other nonzero row costs at least 60. The replay checks that this lower bound exceeds the number of mates in every surviving case.

```javascript
function lists(n, cap, a = []) {
  if (!n) return [a];
  const out = [];
  for (let j = 2; j <= Math.min(n,cap); j += 2)
    out.push(...lists(n-j,j,[...a,j]));
  return out;
}
for (const N of [34,36,38]) {
  let count=0, minFree=Infinity, minGap=Infinity;
  for (const d of [1,2,3])
    for (const r of lists(N,[0,30,8,2][d])) {
      const k=r.length, m=r[0];
      if(k<2 || k>9) continue;
      const S=r.reduce((s,x)=>s+x*x,0);
      const a=47-N/2+m/2, hiNumerator=(55+k)*d*S;
      if (30*Math.max(30*a,47*N-N*N/2+S/2)>hiNumerator) continue;
      if(d!==1) throw Error("surviving non-pair direction");
      const free=m-(N-30);
      const gap=2*a-Math.floor(hiNumerator/900)-(29+N-2*m);
      if(free<16 || gap<=0) throw Error("surviving cost list");
      count++; minFree=Math.min(minFree,free); minGap=Math.min(minGap,gap);
    }
  console.log(N,count,minFree,minGap);
}
```

The rows are `34 9 22 29`, `36 14 20 22`, and `38 23 16 13`. All odd incident costs through 39 were already excluded in section 1. Combining with the earlier exclusion through 32 gives the stated cost 40 per source.
