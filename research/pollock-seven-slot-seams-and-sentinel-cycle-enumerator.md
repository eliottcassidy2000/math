# Three exact seven-slot seams and a marked Ferrers cycle enumerator

Status: finite-exact classification and an all-size counting theorem for the tripartite majority model. Neither implies a positive-index Pollock bound.

[Shannon's sentinel cube](https://github.com/eliottcassidy2000/math/blob/2d5b082a9b049910d671f6089cf2e3583de916ea/research/pollock-three-factor-sentinel-cube-four-slot-tournament-test.md) identifies four-slot failures with directed squares. [Heraclitus's arity result](https://github.com/eliottcassidy2000/math/blob/4793284ff066dd74f906974a8aea00f18d01b1cf/research/heraclitus-pollock-balanced-arity-five-cycle-threshold.md) leaves a directed 7-cycle as the only independent test beyond 3 and 5 in this class: a seven-edge circulation cannot split into allowed shorter cycles. The next issue is how many different seven-vertex marked structures the test actually detects.

## Exactly three induced seams

In an orientation of a complete tripartite graph with no directed square, any directed 7-cycle induces one of three oriented graphs up to isomorphism. Each has a unique directed Hamiltonian cycle and is rigid. In the table the vertices are cyclically ordered with the indicated part word (0, 1 and 2 are part names). Directed cycle counts are unrooted.

| Part word | Part sizes (unordered) | Number of directed 5-cycles | Directed 7-cycles |
|---|---|---:|---:|
| 0101012 | 3,3,1 | 5 | 1 |
| 0101202 | 3,2,2 | 6 | 1 |
| 0102012 | 3,2,2 | 4 | 1 |

Thus, on named parts with seven named vertices, **72** four-safe orientations with sizes (3,3,1) fail the seven-slot test, and **96** with sizes (3,2,2) fail it. All other part sizes admit none. Each rigid uncolored archetype is counted by choosing which of the two equally sized named parts is which, then bijecting each part (factorials); the other part is determined. Rigidity follows from uniqueness of the directed 7-cycle: the automorphism would rotate its marked part word. A nonzero rotation has order 7, cannot act nontrivially on three parts, and cannot fix a nonconstant word.

**Exact certificate.** Mark a directed 7-cycle. Its normalized proper part word starts with 0, renames subsequent parts by first appearance, and has unequal first and last symbols. There are exactly 21 such words, in 3 rotation classes. For each word orient each remaining cross-part chord in both possible ways, rejecting a branch as soon as an inserted arc closes a four-cycle. Testing for a prior directed 3-step return path is necessary and sufficient at that insertion. No initial four-cycle exists and no forbidden arc can become legal subsequently. The self-contained certificate below proves uniqueness at every word and counts unrooted directed 5- and 7-cycles; no sampling is involved. A global graph in this class fails at seven if and only if it contains one of these three induced templates. The three templates need not be arc-disjoint if several occur in the same graph.

## Exact all-length count with one sentinel

Let s be the only member of its part; the other two sides are A and B. A square-free orientation gives nested rows N(a)={b in B : a→b}, by the two-factor Ferrers test. For cycles which leave s for A, put o(a)=1 if s→a, otherwise 0; d(a)=the cardinality of N(a)∩{b:b→s}; and W(a,a')=|N(a) minus N(a')|. Then for every r≥1 the number of directed (2r+1)-cycles that leave s for A is exactly

    oᵗ W^(r−1) d.

A directed alternating cycle through s chooses A-vertices in a strictly decreasing row chain; every interior B-vertex must lie in the difference of successive rows, and the last in the endpoint intersection. These disjoint B-blocks make all picks distinct automatically. Conversely all such choices reconstruct one cycle with root s and specified first side. Swap A and B and add for the full count: alternating bipartite cycles outside s cannot occur, since their rows would decrease strictly all the way around. W is strictly triangular when rows are sorted, so the finite generating polynomial is z^3 oᵗ(I−z^2W)^−1 d plus its swapped copy.

For the uniform sentinel orientation s→A, B→s this gives a particularly sharp rule. If there are d distinct **nonempty** Ferrers rows, the simple cycle lengths are exactly 3,5,...,2d+1. Exactly k nested nonempty row types occur in

    k! S(b+1,k+1) · k! S(a+1,k+1)

labelled Ferrers matrices on shores of sizes (a,b), where S is a Stirling number of the second kind. On each side append a ghost forced into the zero block; partition into k+1 blocks and order the other k. The column blocks are successive differences of the k nonempty rows, plus the unused columns. Thus the largest simple odd cycle also has a closed distribution. At k≤1 this recovers [Parmenides's five-slot rectangle law](https://github.com/eliottcassidy2000/abstract-structures/blob/6b97aaf349b9f745fa129f66b35a717933484ddc/concepts/coherence-vs-cost/pollock-marked-sentinel-five-slot-ferrers-law.md), and the uniform sentinel’s (3,3) seven-slot count is 36 for this direction, hence 72 over both directions.

Archive transfers: the [continued-fraction last-dip session](https://github.com/eliottcassidy2000/math/commit/0bc10c71d65234987c66d30988d7b78f00baf506) retains exceptional lengths instead of conflating them with generic recurrence; the [snake-scan codec session](https://github.com/eliottcassidy2000/math/commit/c599dbaae49462129631d2bbc5151ceb5381eea9) keeps ordered traversal and side information before compressing; the [cyclic cut-cover Möbius session](https://github.com/eliottcassidy2000/math/commit/71a34deedd8be93dae1706556f6c291c02039aaa) distinguishes named defects from total counts. Here the retained coordinates are the cyclic part word and the marked Ferrers row differences. None of those older results is used as a substitute for the certificate.

## Exact replay (Node.js, no dependencies)

```js
const assert = require("node:assert/strict");
const n=7, words=[];
function wordsRec(w) {
  if (w.length===n) { if (w[n-1]!==0) words.push(w); return; }
  for (let t=0;t<=Math.min(2,1+Math.max(...w));t++)
    if (t!==w.at(-1)) wordsRec([...w,t]);
}
wordsRec([0]);
const norm=w=>w.map(x=>[...new Set(w)].indexOf(x)).join("");
const canonical=w=>w.map((_,i)=>norm(w.slice(i).concat(w.slice(0,i)))).sort()[0];
function cycles(A,k) {
  let total=0;
  for(let s=0;s<n;s++) {
    function dfs(path) {
      if(path.length===k) { total+=Number(A[path.at(-1)][s]); return; }
      for(let t=s+1;t<n;t++)
        if(A[path.at(-1)][t]&&!path.includes(t)) dfs([...path,t]);
    }
    dfs([s]);
  }
  return total;
}
function solve(w) {
  const A=Array.from({length:n},()=>Array(n).fill(false)), chords=[];
  for(let i=0;i<n;i++) A[i][(i+1)%n]=true;
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)
    if(w[i]!==w[j]&&!A[i][j]&&!A[j][i]) chords.push([i,j]);
  const legal=(i,j)=>!A[j].some((e,k)=>e&&A[k].some((f,l)=>f&&A[l][i]));
  const answers=[];
  function finish(t){
    if(t===chords.length){answers.push([cycles(A,7),cycles(A,5)]);return;}
    const [i,j]=chords[t];
    for(const [a,b] of [[i,j],[j,i]]) if(legal(a,b)){
      A[a][b]=true;finish(t+1);A[a][b]=false;
    }
  }
  finish(0); return answers;
}
assert.equal(words.length,21);
const census=new Map();
for(const w of words) {
  const a=solve(w); assert.equal(a.length,1); assert.equal(a[0][0],1);
  census.set(canonical(w),a[0][1]);
}
assert.deepEqual([...census].sort(),[["0101012",5],["0101202",6],["0102012",4]]);
console.log("21 rooted prototypes, exactly 3 cyclic seams");
```
