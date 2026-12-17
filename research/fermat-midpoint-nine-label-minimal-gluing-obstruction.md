# The first strict midpoint sweep with all proper shadows realizable

This sharpens the [24-piece Mondrian affine sweep](https://github.com/eliottcassidy2000/math/blob/478876a2efead37794d952c4e0e9a2dd32197c1c/research/fermat-mondrian-24-affine-ratio-tournament-sweep.md). The geometry here is the strict order of the sums (x_i+x_j) for arbitrary real marks (x_1<\cdots<x_n); it is not the set of stretch ratios of the fixed 24-piece layout.

**Threshold.** Triangle-compatible sweep tapes first fail realizability at six labels. Every six-label restriction being realizable suffices through eight labels, but fails at nine. The nine-label failure below satisfies the stronger property that **every proper restriction** is realized by integer marks. Its smallest positive linear cancellation requires exactly five distinct comparisons, even if arbitrary positive weights and monotonicity of the marks are allowed.

## Exact nine-label witness

```text
12 13 23 14 15 16 24 17 25 26 34 27 18 35 19 36 28 37 29 45 46 47 38 39 56 57 67 48 49 58 68 78 59 69 79 89
```

Each token (ij) is the unordered pair {i,j}. In this tape,
- `16 < 24`
- `28 < 37`
- `47 < 38`
- `39 < 56`
- `35 < 19`

Replace (ij) by (x_i+x_j). The two sides contain every label with equal multiplicity, giving (0<0). To check every proper restriction it suffices to check each single deletion. The following integer mark vectors use the surviving labels in ascending order; sorting all pair sums gives exactly the subword with the deleted label removed.

| Delete | Surviving marks |
| --- | --- |
| 1 | 0, 129, 238, 338, 347, 377, 496, 546 |
| 2 | 0, 170, 265, 341, 361, 371, 476, 521 |
| 3 | 0, 90, 280, 351, 361, 381, 481, 527 |
| 4 | 0, 75, 170, 340, 360, 380, 465, 521 |
| 5 | 0, 109, 248, 368, 467, 517, 646, 705 |
| 6 | 0, 109, 258, 387, 487, 546, 685, 755 |
| 7 | 0, 85, 170, 284, 339, 359, 483, 519 |
| 8 | 0, 86, 171, 287, 343, 363, 383, 524 |
| 9 | 0, 89, 209, 308, 378, 387, 437, 546 |

Each inequality has support at most four (monotonicity at most two). In any positive linear cancellation every label of the union occurs at least twice; otherwise its single nonzero coefficient would survive. Thus at most four comparisons involve at most eight labels. A proper restriction would realize them all, a contradiction. The displayed five attain the lower bound. This is a genuine higher-order gluing obstruction, not just a failed six-label test disguised by extra labels.

Exact standalone verification of the witness:

```js
const tape = "12 13 23 14 15 16 24 17 25 26 34 27 18 35 19 36 28 37 29 45 46 47 38 39 56 57 67 48 49 58 68 78 59 69 79 89".split(" ");
const cert = [["16","24"],["28","37"],["47","38"],["39","56"],["35","19"]];
const marks = [[0,129,238,338,347,377,496,546],[0,170,265,341,361,371,476,521],[0,90,280,351,361,381,481,527],[0,75,170,340,360,380,465,521],[0,109,248,368,467,517,646,705],[0,109,258,387,487,546,685,755],[0,85,170,284,339,359,483,519],[0,86,171,287,343,363,383,524],[0,89,209,308,378,387,437,546]];
const at = new Map(tape.map((s,i) => [s,i]));
const v = Array(10).fill(0);
for (const [a,b] of cert) {
  if (!(at.get(a) < at.get(b))) throw Error("certificate orientation");
  for (const i of a) v[i]--;
  for (const i of b) v[i]++;
}
if (v.some(Boolean)) throw Error("nonzero certificate");
for (let d=1;d<=9;d++) {
  const x = [0,...marks[d-1]]; x.splice(d,0,NaN);
  const seen = new Set(); let last = -Infinity;
  for (const ij of tape.filter(t => !t.includes(d))) {
    const [i,j] = [...ij].map(Number), sum = x[i] + x[j];
    if (!(sum > last) || !(i < j) || seen.has(ij)) throw Error("deletion "+d);
    last = sum; seen.add(ij);
  }
  if (seen.size !== 28) throw Error("missing pair");
  if (marks[d-1].some((x,i,a)=>i>0&&x<=a[i-1])) throw Error("marks");
}
```

## Exact sharpness below nine

Triangle checks (ij<ik<jk) for (i<j<k) generate the componentwise pair order. In a linear extension of this order every indicated switch is adjacent: for a third label (k), the relative sequence of its two comparisons with the switched pair forces it outside that pair at switch time, as seen on the three-label subword. Only comparisons of nested pairs (ad) and (bc), (a<b<c<d), remain free. Each has a signed vector of four unit coefficients.

The enumeration below prunes exactly tapes with three distinct oriented comparisons whose vectors add to zero. All such triples live on at most six labels, by the same incidence bound as above. Every realizable tape survives. Comparison with the chamber counts proves all remaining tapes are realized for (n\le8).

| Labels | Triangle-compatible tapes | Surviving triple cancellation | Real sweep tapes |
| --- | ---: | ---: | ---: |
| 3 | 1 | 1 | 1 |
| 4 | 2 | 2 | 2 |
| 5 | 12 | 12 | 12 |
| 6 | 286 | 168 | 168 |
| 7 | 33,592 | 4,680 | 4,680 |
| 8 | 23,178,480 | 229,368 | 229,368 |

For the geometric column use [Kamiya, Orlik, Takemura and Terao, *Ranking patterns of the unfolding model and arrangements*](https://arxiv.org/pdf/math/0404343), Theorem 2.5 and Sections 4–5. A fixed order of the marks sees exactly one (n!)-th of all chambers by coordinate permutation. There is a digit transposition in the paper's last line of Theorem 5.1: the stated chamber total and polynomial both give (9,248,117,760/40,320=229,368), not (229,386).

```js
function survivors(n) {
  const p = [];
  for (let i=1;i<=n;i++) for (let j=i+1;j<=n;j++) p.push([i,j]);
  const id = new Map(p.map((a,i)=>[a.join(""),i]));
  const pred = p.map(([i,j],b)=>p.reduce((m,[k,l],a)=>
    m | ((a!==b && k<=i && l<=j ? 1 : 0) << a),0));
  const vectors=[], side=p.map(()=>[]);
  for(let a=1;a<=n;a++) for(let b=a+1;b<=n;b++)
    for(let c=b+1;c<=n;c++) for(let d=c+1;d<=n;d++) {
      const u=id.get(""+a+d), v=id.get(""+b+c), row=Array(n).fill(0);
      row[a-1]--; row[d-1]--; row[b-1]++; row[c-1]++;
      const k=vectors.length;
      vectors.push(row,row.map(x=>-x));
      side[u].push([v,k]); side[v].push([u,k+1]);
    }
  const index=new Map(vectors.map((v,i)=>[v.join(),i]));
  const bans=vectors.map(()=>[]);
  for(let i=0;i<vectors.length;i++) for(let j=i+1;j<vectors.length;j++) {
    const k=index.get(vectors[i].map((x,a)=>-x-vectors[j][a]).join());
    if(k>j) { bans[i].push([j,k]); bans[j].push([i,k]); bans[k].push([i,j]); }
  }
  let count=0;
  const active=new Uint8Array(vectors.length);
  function visit(left) {
    if(!left) { count++; return; }
    for(let z=left;z;z&=z-1) {
      const bit=z&-z, a=31-Math.clz32(bit);
      if(left&pred[a]) continue;
      const add=side[a].filter(([b])=>left>>b&1).map(([,k])=>k);
      let ok=true;
      for(const k of add) {
        active[k]=1;
        if(bans[k].some(([i,j])=>active[i]&&active[j])) {ok=false; break;}
      }
      if(ok) visit(left^bit);
      for(const k of add) active[k]=0;
    }
  }
  visit((1<<p.length)-1);
  return count;
}
console.log([3,4,5,6,7,8].map(survivors)); // 1, 2, 12, 168, 4680, 229368
```

The local classification and count audit were developed in a parallel enumeration and then replayed independently. The nine-label tape was found by flipping a neighboring incomparable pair in an actual sweep, then looking for a positive cancellation; the integer witnesses and cancellation above certify it without relying on the search.
