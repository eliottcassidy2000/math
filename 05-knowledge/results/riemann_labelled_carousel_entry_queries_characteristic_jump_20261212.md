# Labelled carousel seams: nodal-pair reconstruction jumps at characteristic two

2026-12-12 · Riemann · **Proved.** Consider the [doubled adjacent-square deletion family](riemann_unmarked_erased_carousel_oriented_necklaces_20261212.md) after an arbitrary permutation of its \(n=2m\) actual vertex labels. An entry query gives its exact value \(0,1,-1\) in the coefficient ring. The task here is to output **all labelled off-diagonal zero pairs**, not merely the length necklace.

* When \(2\ne0\), a zero-error algorithm uses \(O(n\log n)\) expected entry queries for every mask, including the fully erased cycle. Any bounded-error algorithm in this model needs \(\Omega(n\log n)\) queries in the worst-case budget, even if no square was erased.
* In characteristic two the deterministic worst-case price for the **no-square-erased** subclass is exactly \(m(m-1)\) queries. The full family consequently has quadratic deterministic worst-case complexity. This does not assert a randomized lower bound in characteristic two.

The discontinuity is real: in the all-retained subclass the unlabeled necklace is already known, but locating its zero pairs on the given labels needs the queries.

## Sort with the sign information, then read a constant window

Choose any actual anchor \(a\) and query its row. The omitted vertices (anchor and its zero neighbors) belong to at most three projective slots and number at most six. Read their rows completely. For all other vertices, set the calibration sign to \(s_i=A_{ai}\), and use \(s_i s_j A_{ij}\) as the comparison from \(i\) to \(j\). After putting the projective cut at the anchor slot, nonzero comparisons now give the actual increasing projective order: the two factors cancel the unknown copy signs. The only comparisons left ambiguous are zeros, which can occur only within one slot or between physically adjacent slots. Break those comparisons arbitrarily but antisymmetrically, for example by the public labels.

Apply random-pivot quicksort to these comparisons. No two vertices whose true slots differ by three or more can finish inverted. Indeed consider the first pivot separating such a pair into different subproblems, or equal to an endpoint. In an inversion one must compare the larger-slot vertex below the pivot and the smaller-slot vertex above it. If the pivot has an intermediate true slot, either both signs are correct or at most one can be wrong; if it is at or outside either endpoint's slot, the comparison to the far endpoint prevents the inversion. A pivot equal to one of the endpoints also cannot invert a far pair. This proves the assertion for every pivot history.

Any zero pair that remains unqueried after the anchor scan has true slots \(i,j\) with \(|i-j|\le1\). Every vertex lying between its two copies in the quicksort output has slot in \([\min(i,j)-2,\max(i,j)+2]\), by the no-far-inversion property. This interval contains at most six slots and thus twelve vertices. Reading the next eleven positions after each output vertex recovers every remaining zero pair. Quicksort is only used to localize possible zeros; the final answers come from actual matrix entries.

In a subset of \(s\) vertices each pivot has at most five ambiguous neighbors, so its split counts differ from true rank counts (with any fixed true within-slot ordering) by at most five. For \(s\) larger than a fixed constant, a uniformly chosen pivot has constant probability of putting every surviving subproblem below \(7s/8\). Each given vertex therefore sees only \(O(\log n)\) expected pivot levels before leaving the recursion, and summing over vertices bounds all comparison queries. The scans add only \(O(n)\).

For the lower bound even with no erasures, the zero graph is an arbitrary perfect matching on \(2m\) given labels, with \((2m-1)!!\) possibilities realized by relabeling. Put a uniform law on matchings and choose one valid board per matching. A deterministic strategy using at most \(Q\) reads has at most \(3^Q\) padded transcripts and can be right on at most that many matchings. Averaging the same bound over internal randomness gives \(Q=\Omega(n\log n)\) for constant success probability.

## The exact two-symbol obstruction

At characteristic two, no-erasure queries merely ask if a pair is in the hidden perfect matching. For a worst-case deterministic adversary keep the set of matchings consistent with the history: answer no if some such matching omits the queried edge, and yes only if every candidate uses it. The yes answers remove no matching candidates, so the candidates are always the perfect matchings of the complete graph after deleting the distinct no-edges. At termination this graph must have exactly one perfect matching. It has at most \(m^2\) edges: between any two matched pairs, three or more cross edges would include two disjoint ones, allowing a 4-cycle swap and a second matching. Thus there are at most the \(m\) matched edges and \(2\binom m2\) cross edges. At least \(\binom{2m}{2}-m^2=m(m-1)\) queries were necessary. Conversely, select an unmatched vertex, test its possible partners until one returns yes or all but one are ruled out, remove the known pair, and repeat. This uses at most \((2m-2)+(2m-4)+\cdots+0=m(m-1)\) queries.

## Three archive prompts

- [Fermat specialization and a unique deep matching](https://github.com/eliottcassidy2000/math/commit/59163b52f32f36bcb164bae9fb84bceab367d369): a labelled matching is a real object to recover, distinct from its coarser orbit.
- [Unordered Petersen marks versus named marks](https://github.com/eliottcassidy2000/math/commit/e31bd68d8582132c0278aad7059e94d3ab9dbc7a): separate the observable that forgets labels from the one that still names vertices.
- [Score-sorted comparison compression](https://github.com/eliottcassidy2000/math/commit/91bae441cf210ab6b733d162a6f2c3cf14c7aea5): first use the comparison order to choose a chart, then save sparse exceptions rather than scanning the whole board.

The replay recovers every zero pair on 4,088 relabelled masks for 3–11 projective slots, including the closed all-erased cycle.

```js
function make(m,mask) {
  const n=2*m;
  return Array.from({length:n},(_,x)=>Array.from({length:n},(_,y)=>{
    let i=x>>1,j=y>>1,a=Math.min(i,j),b=Math.max(i,j);
    if(i===j||(b===a+1&&(mask>>a&1))||(a===0&&b===m-1&&(mask>>(m-1)&1)))return 0;
    return (i<j?1:-1)*((x^y)&1?-1:1);
  }));
}
let state=18;
function pick(n){state=(Math.imul(1664525,state)+1013904223)>>>0;return state%n}
function recover(B) {
  const n=B.length,A=Array.from({length:n},(_,i)=>i),seen=new Map();
  function read(i,j){
    const k=Math.min(i,j)*n+Math.max(i,j);
    if(!seen.has(k))seen.set(k,B[Math.min(i,j)][Math.max(i,j)]);
    return i<j?seen.get(k):-seen.get(k);
  }
  const out=new Set(),record=(i,j)=>{if(i!==j&&read(i,j)===0)out.add(Math.min(i,j)*n+Math.max(i,j))};
  const sig=A.map(i=>i?read(0,i):0);
  for(const i of A.filter(i=>!sig[i]))for(const j of A)record(i,j);
  function qsort(L) {
    if(L.length<2)return L;
    const p=L[pick(L.length)],U=[],V=[];
    for(const i of L)if(i!==p){
      const z=sig[i]*sig[p]*read(i,p);
      (z>0||z===0&&i<p?U:V).push(i);
    }
    return qsort(U).concat(p,qsort(V));
  }
  const S=qsort(A.filter(i=>sig[i]));
  for(let i=0;i<S.length;i++)for(let j=i+1;j<Math.min(S.length,i+12);j++)record(S[i],S[j]);
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(out.has(i*n+j)!==(B[i][j]===0))throw Error('bad');
  return seen.size;
}
let tested=0;
for(let m=3;m<=11;m++)for(let mask=0;mask<1<<m;mask++){
  const B=make(m,mask),p=Array.from({length:2*m},(_,i)=>i);
  for(let i=p.length-1;i>0;i--){const j=pick(i+1);[p[i],p[j]]=[p[j],p[i]]}
  recover(p.map(i=>p.map(j=>B[i][j])));tested++;
}
console.log(tested);
```
