# Erdős 19: a round-robin certificate for the one-center family

**Status.** Exact constructive reduction and bounded exhaustive certificate, not a proof of full EFL. [The catalog target](https://conjectures.io/problems/erdos19-erdos-19) is the all-orders statement, listed as open on 2026-12-11. The [Annals theorem](https://annals.math.princeton.edu/2023/198-2/p02) addresses every sufficiently large order. The result below covers a specific family by an elementary argument and explicitly tests its small orders.

## From the clique cover to a necklace of petals

In the usual dual formulation, cliques are hypergraph vertices, and an original graph vertex induces the hyperedge consisting of its incident cliques. Two cliques share at most one vertex, so the dual is linear. Hyperedges of size one are filled last in the original graph: each has only one clique's colors to avoid, and each clique contains exactly n vertices. Assume all dual hyperedges of size at least three pass through a vertex v. All dual edges through v, after v is removed, give disjoint nonempty petals. Add uncovered vertices as singleton petals, adding dummy edges through v if necessary. Complete the graph of remaining ordinary edges to contain every pair between different petals and none within a petal. This is a superhypergraph by linearity, so coloring it suffices. Up to isomorphism it is specified by the partition of n−1 into petal sizes.

Fix distinct finite labels on the exterior vertices in Z/m. Use color x+y mod m on ordinary edge xy. At a labeled vertex, all such colors are already distinct. Write D for the unoccupied labels and P for the label set of a petal. The *exact* list of colors available to the dual edge v∪P, if this exterior coloring is frozen, is

```
C(P) = { c in Z/m : c − P is contained in P ∪ D }.
```

Indeed the only possible ordinary neighbor of x in color c is c−x, and that neighbor is present exactly when it is in another petal. An injective choice from the lists is necessary and sufficient, since all the petal edges meet at v. With s completely unused extra colors, the exact Hall deficit criterion is max_I (|I| − |union_{i in I} C(P_i)|) ≤ s. With no holes, any nonempty C(P) is one coset of the translation stabilizer of P: two center reflections compose to a translation, and a preserving translation composed with a preserving reflection gives another preserving reflection. In particular for an odd prime m a proper nonempty petal has at most one candidate.

Label consecutive blocks. P=[l,l+k−1] always admits c=2l+k−1 mod m. In the following choices m is odd, so two different blocks of the same size parity never collide: their lifted c are distinct, lie in [0,2m−2], share a parity, and a nonzero difference divisible by m would have to be ±m. Every residue therefore appears at most twice. This gives two finite certificates:

* For **even n**, put m=n−1 and use no holes. An ordering with at most one repeated center suffices, by assigning a repeated petal color m, unused on all ordinary edges.
* For **odd n**, put m=n and leave the label 0 unused. A block ordering with distinct centers for all real petals suffices. This strict sufficient test does not count any bonus colors from the hole.

## Two unconditional consequences

If at most one petal differs in size parity from all the others, this method proves the n-color bound **at every order**. The all-same-parity case uses the collision statement directly. In the even order case the exceptional petal can cause only one repeat. For odd order, let that petal be [1,k] next to the hole. It has both colors k and k+1: the two reflections map it to [0,k−1] and [1,k]. If another petal meets either color, its lifted center must be m+k or m+k+1, since it starts at label ≥k+1. The other petals' lifted centers all have the same parity and so cannot occupy both possibilities. Use the surviving color.

One spare really can be necessary in the **frozen no-hole cyclic bank**, even with arbitrary nonconsecutive labels. If the sizes are (2,1,…,1), put the two-element petal at {a,b}. Its only center is a+b, because an odd cyclic group has no fixed two-element set under two distinct center reflections. The unique label x=(a+b)/2 is neither a nor b, and the singleton {x} can use only color 2x=a+b. This is a fault of the bank, not a lower bound against other exterior colorings.

## Exact finite certificate

The replay enumerates every partition and searches the cyclic block placements as above. For no-hole placement it fixes the first occurrence of the smallest block by cyclic translation. For one-hole placement it fixes the hole at label zero and searches for a linear order of the real blocks starting at one. It skips indistinguishable equal blocks, tries zero collisions before one when an unused color is available, and independently builds the complete colored saturated instance and checks every vertex-color incidence.

The verified range is **all one-center instances through n=40**. The audit covers 97,446 even-order partitions and 80,524 odd-order partitions, checking 87,618,296 ordinary exterior edges in the final certificates. In 773 even-order partitions no ordering in this no-hole interval scheme has all distinct centers, but each admits one repeat. Every odd-order partition examined has a distinct-center order, without needing the hole's bonus colors.

A follow-up purely in integer combinatorics: prove the even-order one-repeat and odd-order distinct-center necklace statements for arbitrary sizes, or find the smallest failing partition before investing in a formalization. The Hall lists allow additional nonconsecutive placements; in particular a failing interval search would not refute EFL. The next genuinely wider hypergraph class is to allow big edges through either of two designated vertices.

## Three older mechanisms read in this repo

* [S501c / THM-378](https://github.com/eliottcassidy2000/math/commit/01fac563e006f7f99782b77fa3e14151d5e8b8cf) uses complementary perfect matchings to construct a double round-robin voltage lift. Here the odd cyclic rounds come from a different matching mechanism, the reflections x ↦ c−x with one bye.
* [THM-2545](https://github.com/eliottcassidy2000/math/commit/2cba7c8913bd7820dadb8d48e381fd24a1911b80) reduces prescribed word arrivals to weighted Hall inequalities, tested independently by integer flow. The fixed-schedule insertion problem above is the unit-capacity analogue; its deficiency, not just list sizes, is the invariant.
* [S682 / HYP-2263](https://github.com/eliottcassidy2000/math/commit/c136da72a8fac6804d728b320a748271d6c02eaf) distinguishes vertex colorings from edge constraints and audits deletion-contraction on tournament paths. Here the incidence dual transfers vertex coloring of a union of cliques into hyperedge coloring, and deleting the hinge lends a constructive decomposition. This is not an application of the Tutte recurrence.

## Replay (JavaScript, no dependencies)

```javascript
function* partitions(n, lo=1) {
  if (n===0) { yield []; return; }
  for (let x=lo; x<=n; ++x)
    for (const a of partitions(n-x,x)) yield [x,...a];
}
function find(a,m,hole,budget) {
  const b=a.slice(), order=[];
  let first=hole ? 1 : a[0], used=0n;
  if (!hole) { order.push(a[0]); b[0]=0; used=1n<<BigInt(a[0]-1); }
  function dfs(l,S,k) {
    if (order.length===a.length) return true;
    let prev=0;
    for (let i=0;i<b.length;++i) if (b[i] && b[i]!==prev) {
      const z=b[i]; prev=z;
      const t=1n<<BigInt((2*l+z-1)%m), v=(S&t)?1:0;
      if (v>k) continue;
      b[i]=0; order.push(z);
      if (dfs(l+z,S|t,k-v)) return true;
      order.pop(); b[i]=z;
    }
    return false;
  }
  return dfs(first,used,budget) ? order : null;
}
function verify(a,m,hole) {
  const n=hole?m:m+1, petal=new Int16Array(m).fill(-1);
  const used=Array.from({length:m+1},()=>new Uint8Array(n));
  const root=m, rootColors=new Set(); let l=hole?1:0, edges=0;
  function mark(v,c) {
    if (c<0 || c>=n || used[v][c]) throw Error("Improper at "+v+","+c);
    used[v][c]=1;
  }
  for(let i=0;i<a.length;++i) {
    const z=a[i]; let c=(2*l+z-1)%m;
    if(rootColors.has(c)) c=m;
    if(rootColors.has(c)) throw Error("Extra repeat");
    rootColors.add(c); mark(root,c);
    for(let x=l;x<l+z;++x) {petal[x]=i; mark(x,c);}
    l+=z;
  }
  if(l!==m) throw Error("Incomplete placement");
  for(let x=hole?1:0;x<m;++x)
    for(let y=x+1;y<m;++y) if(petal[x]!==petal[y]) {
      const c=(x+y)%m; mark(x,c); mark(y,c); ++edges;
    }
  return edges;
}
let tally={even:0,odd:0,forcedExtra:0,outerEdges:0};
for(let m=1;m<=39;m+=2) {
  let last={m,even:0,odd:0,forcedExtra:0};
  for(const a of partitions(m)) {
    let w=find(a,m,false,0);
    if(!w) {++last.forcedExtra; w=find(a,m,false,1);}
    if(!w) throw Error(a.join(","));
    ++last.even; tally.outerEdges+=verify(w,m,false);
  }
  for(const a of partitions(m-1)) {
    const w=find(a,m,true,0);
    if(!w) throw Error(a.join(","));
    ++last.odd; tally.outerEdges+=verify(w,m,true);
  }
  for(const k of ["even","odd","forcedExtra"]) tally[k]+=last[k];
  console.log(JSON.stringify(last));
}
console.log(JSON.stringify(tally));
```
