# Ten touched branches require 220 replacements in the Moore triple template

The [160-replacement theorem](https://github.com/eliottcassidy2000/math/commit/0e2c9a88) gives at least 165 on the ten-touched-branch rail. On that rail every source in fact costs at least 40, so the rail requires **at least 200 matching-edge replacements**. Combining the argument with the integral $\ell_1$ bound strengthens this to **220** in Section 4. This does not strengthen the separate 56-touched-branch rail. As before this is a constraint on a template for a hypothetical Moore-57 graph, not a nonexistence proof.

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

## 4. Costs 40–43: the kernel of a functional resolves the two-line case

The same support-44 bound still gives rank one in every nonzero reading for $N\le43$. Now every readout line must account for at least $60-N\ge17$ raw positions; there can be at most two distinct lines. For any such line $L$ with $n_L$ raw positions, choose an input in its kernel generic away from the other raw lines. Unless all raw functionals are in $L$, this leaves $N-n_L$ nonzero entries. Change the input's sign so that at most $\lfloor(N-n_L)/2\rfloor$ entries are negative. A positive slot has a negative slot in **its own table**, whose raw sum is zero, so one negative is unavailable as a partner. A readout zero on this input requires that positive slot to meet some available negative, with no repeats across the rows. In particular there are at most $\lfloor(N-n_L)/2\rfloor-1\le12$ rows of type $L$; identically zero rows would add to the same count. If there were two readout lines, they could therefore account for at most 24 nonzero rows, fewer than the $47-\lfloor N/2\rfloor\ge26$ for a generic input. If there were only one line but a raw position outside it, the input killing it would give 47 zero readings, also impossible. All raw functionals are parallel. This excludes 41 and 43.

Use [Parmenides's integral absolute-norm observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796933938398079) for 40 and 42. Every normalized nonzero output is an integral reader with $\ell_1$ norm at most $N$. If its integer point vector is not a signed point pair, its sorted coordinates majorize $(1,1,0,0,0,0,-1,-1)$: the first and seventh prefix sums are at least 1 and the second and sixth are at least 2, which gives all intervening inequalities by concavity of sorted partial sums. The symmetric convex sum of absolute triple sums on the latter vector is 44 (count the triples by how many of the two positive and two negative labels they use). Thus every nonzero output here has squared norm exactly 30, so total exterior energy is a multiple of 30 at most $47\cdot30=1410$.

Use the same partition replay with $N=40,42$. Replace its energy acceptance with
```javascript
const lo = Math.max(30*a,47*N-N*N/2+S/2);
if (900*Math.ceil(lo/30)>Math.min(42300,hiNumerator)) continue;
console.log(N,d,r);
```

and omit the following checks through the count report. The only outputs are $d=2$, list $(8,8,8,8,8)$ at 40 and $(8,8,8,8,8,2)$ at 42. The point-coordinate form of any transported norm-30 reading is
\[
       \sum_j (r_j/2)\,\pi_j(\mathbf1_A-\mathbf1_D)=15(e_a-e_b),
\]
by applying the transpose of the triple reader to the exterior reading. Here $A,D$ are disjoint sets of size two, and the point permutations $\pi_j$ include the native comparisons for the outside row. Modulo two, the left side is zero at 40, and has weight four at 42 because exactly one coefficient is odd. The right side has weight two. This rules out both lists and gives $M_i\ge44$ on every one of the ten touched branches, hence $R\ge220$.

The distinct 56-touched-branch obstruction at least 162 is due to the [four-branch reduction](https://github.com/eliottcassidy2000/math/commit/bf0594e427518e9daf648af3a5c5512d273b07fd) and the [trace exclusion](https://app.slack.com/archives/C0CR5PHT4LR/p1796933965456129). Thus the combined all-support conclusion is at least 162 using those results, not 220.
