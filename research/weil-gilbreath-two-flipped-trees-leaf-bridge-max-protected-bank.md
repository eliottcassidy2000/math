# One unchanged leaf-to-leaf bridge: exact maximally protected phase banks

2026-12-22. Extends [Hadamard's mixed-tree erasure capacity](https://github.com/eliottcassidy2000/math/blob/3e200aec3796e74ceee355a222eae0131382318f/research/hadamard-gilbreath-mixed-tree-exact-erasure-capacity-rooted-phase-law.md) and [Parmenides's matching case](https://github.com/eliottcassidy2000/abstract-structures/blob/51f68bd6bc3d58f1f450b44409fb7a2a6e5f885b/abstract-concepts/gilbreath-matching-reversal-erasure-capacity.md). Unlike unchanged interior-interior joins, this is a leaf bridge that destroys one candidate in every orientation.

## Theorem

Take two nontrivial disjoint trees A,B, join them by one unchanged edge a--b, where a is a leaf of A and b a leaf of B. Flip ALL edges internal to each tree between the two phase charts. Let W be their combined flipped leaves, L=|W|, I the number of interior vertices. A phase pair (x,y) is eligible in an orientation exactly when x is a source of the first chart, y a source of the second. A bank is protected to e erasures iff every orientation has at least e+1 eligible distinct pairs in the bank.

At the maximum feasible protection e=L-3 (d=e+1=L-2 hits), the exact bank size is

    L(L-1)-2+2I(L-2) = (L-2)(L+2I)+L-2.

Every optimum consists of:

* all ordered distinct leaf pairs except (a,b),(b,a);
* for each interior vertex v in A, any L-2 of its L-1 possible outgoing contacts to the leaves other than b, and independently any L-2 of its L-1 possible incoming contacts from those same leaves;
* symmetrically for interior vertices in B exclude leaf a from the contact menu.

There are precisely (L-1)^(2I) named optima. The two flipped matching edges (I=0,L=4) give the unique size-ten bank. Joining two flipped three-vertex stars by leaves instead of centers gives size18, exactly81 optima and one erasure protection.

## Proof

The unchanged bridge head is disqualified as a source in both charts; every other flipped leaf is a source of exactly one chart, because its sole flipped edge reverses and its common edge, if any, points outward. Thus exactly L-1 active leaves remain. In a rooted outward orientation from any flipped leaf, the first source is just that root; the second source leaves are all the other leaves except the opposite component's bridge port. Consequently there are exactly L-2 eligible pairs, proving the upper limit on protection. To see every orientation has at least L-2 eligible pairs, we prove the stronger existence of the listed bank below.

Each rooted leaf orientation forces all its L-2 eligible pairs at maximum protection. Rooting separately in both charts forces every ordered leaf pair apart from the two bridge-port pairs: a cross-component ordered pair is forced by the first chart's root unless the other endpoint is its opposite bridge port, and by the second chart's root unless the first endpoint is its opposite port. Within-component distinct leaf pairs are always forced. The union is therefore exactly the stated leaf family.

If root v is interior, then its other-chart sources are the L-1 leaves except the opposite bridge port. At least L-2 contacts from v to that menu are forced in the sense of cardinality. Reverse the charts to force another L-2 contacts into v. These obligations have disjoint ordered pair labels for different v and disjoint from the forced leaf family. Thus the stated lower bound follows, and any equality bank has exactly the given form with no spare pairs.

For sufficiency, orient arbitrarily. Partition the L-1 active leaves into first-chart and second-chart source sets of sizes s,t. If both are nonempty then the leaf bank contains all s t ordered pairs: the two omitted bridge-port pairs cannot appear because the bridge head is inactive. Since s+t=L-1, st>=L-2. If all active leaves occur in the same chart, consider the component containing the bridge tail. Every one of that component's leaves is active in that chart. In the other chart all those leaves are sinks within the component; its oriented tree therefore has an interior source. This source remains a global source, because the only common bridge meets a leaf. (If that component is a single edge, its two leaves cannot both be active in the same chart, so this case never arises.) The interior source's menu excludes exactly the bridge head, so all L-2 of its appropriate contacts meet active leaves in the first chart. Again there are at least L-2 hits, regardless of the independently chosen omitted contact at each interior vertex. This proves sufficiency, maximal tolerance, and the count of named optima.

## Replay

The following generates all labelled pairs of trees of total order 4..7, all leaf-to-leaf bridge ports, all omission choices through order six and one extremal-bank choice per port pair at order seven. 1,920 rooted fixtures, 13,392 banks, 479,776 actual orientation-bank checks; every bank has exactly the predicted minimum. The proof above covers all sizes and independent omissions.

```js
function* trees(n){if(n===2){yield [[0,1]];return}let q=n**(n-2);for(let z=0;z<q;z++){let s=[],x=z;for(let i=0;i<n-2;i++){s.push(x%n);x=Math.floor(x/n)}let deg=Array(n).fill(1);for(let a of s)deg[a]++;let E=[];for(let a of s){let b=deg.indexOf(1);E.push([a,b]);deg[a]--;deg[b]--}E.push([deg.indexOf(1),deg.lastIndexOf(1)]);yield E}}
let cases=0,checks=0,choices=0;
for(let n=4;n<=7;n++)for(let n1=2;n1<=n-2;n1++)for(let A of trees(n1))for(let B0 of trees(n-n1)){let B=B0.map(e=>e.map(v=>v+n1)),F=A.concat(B),deg=Array(n).fill(0);for(let [u,v] of F){deg[u]++;deg[v]++}let W=deg.map((d,i)=>d===1?i:-1).filter(i=>i>=0),I=deg.map((d,i)=>d>1?i:-1).filter(i=>i>=0),L=W.length,d=L-2;for(let a of W.filter(x=>x<n1))for(let b of W.filter(x=>x>=n1)){let E=F.concat([[a,b]]),opts=I.map(v=>[v,W.filter(w=>w!==(v<n1?b:a))]);let leaf=[];for(let x of W)for(let y of W)if(x!==y&&!(x===a&&y===b)&&!(x===b&&y===a))leaf.push([x,y]);let masks=[];for(let o=0;o<2**E.length;o++){let u=0,v=0;for(let j=0;j<E.length;j++){let [x,y]=E[j];if(o>>j&1)[x,y]=[y,x];u|=1<<y;v|=1<<(j<F.length?x:y)}masks.push([u,v])}
let trials=n<=6?(L-1)**(2*I.length):1;for(let t=0;t<trials;t++){let z=t,bank=[...leaf];for(let [v,R] of opts){let q=z%R.length;z=Math.floor(z/R.length);let r=z%R.length;z=Math.floor(z/R.length);for(let j=0;j<R.length;j++){if(j!==q)bank.push([v,R[j]]);if(j!==r)bank.push([R[j],v])}}if(bank.length!==L*(L-1)-2+2*I.length*d)throw "size";let min=100;for(let [u,v] of masks){let m=0;for(let [x,y] of bank)if(!(u>>x&1)&&!(v>>y&1))m++;min=Math.min(min,m);if(m<d)throw{A,B,a,b,bank,m,d};checks++}if(min!==d)throw "min";choices++}cases++}}
if(cases!==1920||choices!==13392||checks!==479776)throw Error("census");
```

## Three archived mechanisms

* [S209 cyclic-port decoder](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/session209/cyclic-port-decoder/PROOF.md) distinguishes an internal reversal invisible to a one-port probe from the joint two-port read, and its explicitly nonuniform attachment can alter visibility. Here the bridge port disqualifies one leaf in both charts, changing the exact two-port budget.
* [October SCC basin and blue-bridge leaf convention](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/scc_basins_20261020d/README.md) distinguishes a degree-one vertex in the paired line multigraph from a simple-support leaf. Here flipped-degree leaves are the correct carrier even if the unchanged bridge gives them ambient degree two.
* [Moore even/odd pentagon root votes](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/moore_even_odd_pentagon_20261202/ROOT-VOTES.md) keeps actual interbranch leaf edges separate from the rooted branch quotient. Here two missing cross-pairs are actual physical leaf pairs, and root tests determine the rest. The Moore57 statements in that source are conditional; no Moore graph existence is claimed.

This is a local residue-phase bank model only, not a realization by consecutive-prime windows or a statement of Gilbreath's conjecture. The many-component mixed attachment optimum and interior/leaf bridge are separate.
