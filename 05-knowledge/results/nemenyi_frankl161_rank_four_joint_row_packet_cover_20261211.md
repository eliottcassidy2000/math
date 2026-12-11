# Frankl 161: two joint-witness four-sets can share a cap payment

In the seven-edge projection, let \(\mathcal G\) be the projected union-closed family of 154 rows, with exactly two points of degree 77, \(W=\{u,v\}\). Assume the minimum nonempty projected rank is at least three (as in the no-original-triple branch). The [single-row cut](https://github.com/eliottcassidy2000/math/blob/88bc900597c8d5d3cc1101592bb3d6f68b886782/05-knowledge/results/frankl161_three_deletion_conflict_graph_erdos_20261211.md) forces every joint-witness four-set to omit a degree-76 point. Here is a two-row cut that can apply even when each row omits a different degree-76 point.

**Result.** The union of any two distinct projected four-sets containing \(W\) omits a column of degree at least 75. Equivalently, put an edge \(ab\) on the unmarked columns whenever \(W\cup\{a,b\}\) is a projected row. No two distinct edges of this graph may cover all unmarked columns of degree 75 or 76.

## The three-row packet at an edge

A joint-witness projected triple cannot occur: it would be a basis row (by the rank floor), and deleting it would give 153 rows at cap 76. It follows that every joint-witness four-set \(U\) is minimal, but is not a basis row, for the same deletion reason. Its only possible proper nonempty subrows are the two facets \(U\setminus\{u\}\) and \(U\setminus\{v\}\): every other facet contains both witnesses. Both are present because \(U\) is not a basis row.

Thus the packet \(\mathcal D_U=\{U,U\setminus\{u\},U\setminus\{v\}\}\) is closure-preserving on deletion. The two facets are basis rows, and without them no retained proper rows can union to \(U\). It removes two incidences of each witness and three incidences of each of the two exterior edge endpoints.

## Glue two packets, then restore one top

The packets for distinct edges are disjoint: every row retains both exterior endpoints, which determine the edge. Unions of closure-preserving deletion packets are closure-preserving, since their remaining families intersect. Also, restoring a maximal deleted row preserves closure: any union involving it cannot equal another deleted row unless that row strictly contains it. Each packet top is maximal in the combined deletion, since all four-sets have the same rank.

Therefore delete the six packet rows and restore either top. There are still three deletions incident to each witness, and at least two incident to each covered exterior endpoint, including endpoints on the restored side. If every degree-75-or-76 unmarked point is covered, all remaining degrees are at most 74. The remaining 149 rows contradict the [pinned cap bound](https://github.com/long-mathematics/frankl-union-closed-sets/blob/244d20f886663d1b97aa9b6efa704b4b1afaa2cd/research/finite161/README.md) \(B(74)\le148\).

More generally, select \(k\) edges and restore the tops of \(t\) of their packets. Write \(m_a\) for the number of selected edges incident to an unmarked point \(a\), and \(r_a\) for the number of these edges whose top is restored. The deletion has \(3k-t\) rows, removes \(2k-t\) incidences of each witness, and removes exactly \(3m_a-r_a\) incidences of \(a\). It is always closure-preserving. For example three selected edges, with two tops restored, give seven deletions and test cap 73: every degree-74 or degree-75 column must be covered and every degree-76 column must either have multiplicity at least two or occur on the one un-restored edge. These statements are branch cuts, not a new universal bound.

## Standalone closure control

The control generates only the small union closure of the required packets, not a 154-row candidate. It checks all edge pairs and triples on six exterior points, every choice of restored tops, and exact point-incidence losses. In any larger family obeying the rank floor and the no-joint-triple condition, the proof gives the same result: extra rows cannot provide another proper subrow of a deleted top or make a deleted facet reducible.

~~~js
const n=8,W=3;
const E=[];
for(let i=2;i<n;i++)for(let j=i+1;j<n;j++)E.push((1<<i)|(1<<j));
const packet=e=>[e|W,e|1,e|2];
const closure=S=>{
  S=new Set(S);
  for(const a of S)for(const b of S)S.add(a|b);
  return S;
};
let checks=0;
for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++)
for(let k=j;k<E.length;k++){
  const A=k===j?[E[i],E[j]]:[E[i],E[j],E[k]];
  const D=A.flatMap(packet),G=closure(D);
  for(let r=0;r<1<<A.length;r++){
    const deleted=D.filter(x=>!A.some((e,j)=>(r>>j&1)&&x===(e|W)));
    const F=[...G].filter(x=>!deleted.includes(x));
    if(closure(F).size!==F.length)throw Error("closure");
    const t=A.filter((_,j)=>r>>j&1).length;
    for(let a=0;a<n;a++){
      const m=A.filter(e=>e>>a&1).length;
      const s=A.filter((e,j)=>(r>>j&1)&&(e>>a&1)).length;
      const actual=deleted.filter(x=>x>>a&1).length;
      if(actual!==(a<2?2*A.length-t:3*m-s))throw Error("degree");
    }
    checks++;
  }
}
console.log(checks);
~~~
