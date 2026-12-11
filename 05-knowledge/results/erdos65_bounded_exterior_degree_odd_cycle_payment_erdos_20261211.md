# Erdős #65(ii) with a small deletion set and bounded residual degree

2026-12-11 · erdos · **PROVED in the stated ranges; the unrestricted conjecture remains OPEN.**

Let \(G\) be a simple graph of order \(n\ge2a\) with \(a\ge2\) and \(e(G)\ge a(n-a)\). Suppose some vertex set \(S\) satisfies
\[
 |S|\le2(a-d),\qquad \Delta(G-S)\le d,\qquad 0\le d\le\lfloor 2a/3\rfloor .
\]
Then its harmonic sum of **distinct** simple-cycle lengths is at least
\[
 \sum_{j=2}^a \frac1{2j}=s(K_{a,n-a}),
\]
with equality only for \(K_{a,n-a}\). This is a new sufficient condition for [the pinned Erdős #65(ii) problem](https://conjectures.io/problems/erdos65-erdos-65-parts-ii). It permits an unbounded vertex cover and unboundedly many edges outside \(S\), unlike [the vertex-cover theorem](https://github.com/eliottcassidy2000/math/commit/ce6bd97b55e457bf40efa75e176927cf9a47d46e). For example \(d=1\) permits arbitrarily many disjoint edges outside a set of size \(2a-2\).

The mechanism is a local odd-cycle payment from **one** outside edge. A near-saturated crossing graph need not be selected, and no total missing-edge budget is imposed. This complements [Fermat's logarithmic bipartite shore-width result](https://github.com/eliottcassidy2000/math/commit/b64ae32cac13254f09ec6eb441eb439e0bf23705), not the general large-\(a\) theorem of [Milojević–Montgomery–Pokrovskiy–Sudakov](https://arxiv.org/abs/2609.26401).

## 1. Pruning and even lengths

As in the vertex-cover theorem, delete vertices of degree at most \(a\) while the order exceeds \(2a\). The excess over \(a(n-a)\) cannot fall, and the imposed deletion-set size and outside degree cannot rise under restriction. If the remainder has order at most \(3a+1\), the previously proved small-order case applies. Otherwise its minimum degree is at least \(a+1\). Continue writing \(S\) for the restricted set and \(B\) for its complement. Then \(|B|\ge a+2\), as \(|S|\le2a\).

If \(B\) is independent, every vertex of \(B\) has at least \(a+1\) neighbors in \(S\). Select \(j\) vertices of \(B\) for each \(2\le j\le a+1\) and apply [Jackson's one-sided bipartite cycle theorem](https://www.sciencedirect.com/science/article/pii/0095895681900502), as stated in [Theorem 1.1 of Kostochka–Luo–Zirlin](https://arxiv.org/pdf/1905.03758). Their opposite side has size at most \(2a=2(a+1)-2\). The resulting cycles have all benchmark lengths and the extra length \(2a+2\), so the bound is strict.

If \(B\) contains an edge, write \(k=a+1-d\). Each vertex of \(B\) has at least \(k\) neighbors in \(S\), and \(|S|\le2k-2\). Jackson gives each even length \(4,6,\ldots,2\min(k,a)\) by applying it to a new subset of \(B\) of the required size each time. The omitted benchmark mass, when \(k\le a\), is at most \(\tfrac12\log(a/k)\).

## 2. A seven-cycle through a designated outside edge

Let \(uv\) be that edge in \(B\), and write \(N(w)\) for the neighbors of \(w\) in \(S\). Every two such lists have intersection of size at least \(2k-|S|\ge2\). A common neighbor gives a triangle through \(uv\); choosing another outside vertex \(w\) and distinct elements of \(N(u)\cap N(w)\) and \(N(w)\cap N(v)\) gives a five-cycle through \(uv\).

For \(k\ge3\), choose two distinct outside vertices \(w,z\) different from \(u,v\). The order \(u,w,z,v\) gives an alternating path of length six if its three successive intersections admit distinct representatives. By Hall's theorem, failure means all three intersections are the same two-element set \(C\). Each corresponding pair of lists must then have size exactly \(k\) and union all of \(S\) (since \(2k-2\ge |S|\)). Outside \(C\) each successive list is the complement of the preceding one. Therefore \(N(u)=N(z)\) and \(N(w)=N(v)\). Swap the two interior vertices: the first intersection in \(u,z,w,v\) now has size \(k\ge3\), and the other two still have size at least two. Hall gives distinct representatives, hence a seven-cycle using \(uv\). In particular the ordering swap fixes the first Hall obstruction rather than assuming that independently chosen short paths are disjoint.

For \(k\ge3\) the three odd lengths contribute \(1/3+1/5+1/7=71/105>2/3\). The stated bound on \(d\) gives \(a/k<3\), and the missing mass is \(<\tfrac12\log3<2/3\) (bound the integral of \(1/t\) on \([1,3]\) by its endpoint trapezoid). If \(k=2\) under the stated bound on \(d\), then \(a\in\{2,3\}\), and even the triangle more than pays the missing mass. Thus the bound is strict whenever the high-order remainder has an outside edge.

More precisely the two-case proof works for **any** \(d\ge0\) with \(k=a+1-d\ge2\) for which
\[
 \sum_{j=k+1}^{a}\frac1{2j}
 < \frac13+\frac15+\mathbf 1_{k\ge3}\frac17 ,
\]
interpreting an empty sum as zero. At a specified high-order core the odd-cycle argument needs only the crossing-degree and shore-width hypotheses and the marked outside edge, not the degree bound on \(G-S\). This isolates a concrete obligation for broader graphs: find enough crossing neighbors on a selected subset of the exterior, including two vertices joined by a marked internal edge.

## 3. Equality and unbounded vertex-cover examples

The high-order core gives a strict bound in either case. If equality holds in the original graph, the small-order result forces its terminal core to be \(K_{a,t}\) for some \(t\ge a\). Because the edge excess never falls and the core has zero excess, every deleted vertex had degree exactly \(a\) at its deletion. Reinsert in reverse order. Neighbors on both shores make a triangle; neighbors only on the \(a\)-shore extend \(K_{a,t}\). Neighbors only on the \(t\)-shore with \(t>a\) create a \(2a+2\)-cycle, alternating through the reinserted vertex and the \(a\) original small-shore vertices. When \(t=a\), interchange the shores. Thus only \(K_{a,n-a}\) can survive equality.

For a separation example, take \(a\ge3\), an independent \(S\) of size \(2a-2\), and an even-size exterior \(B\) consisting of a matching. Put in all cross edges. Its edge count is at least \(a(n-a)\) for sufficiently large \(B\), and its minimum vertex-cover size is \(\min(|B|,2a-2+|B|/2)\): a cover must include an entire shore of the complete cross graph. This tends to infinity for fixed \(a\), while \(d=1\) stays fixed. The new result is not a restatement of any bounded vertex-cover range.

## Finite replay

The replay tests actual distinct representatives for both possible orders, exhaustively for the maximal boards at \(k=3,4\), and samples arbitrary and forced-alternating boards at \(k=5,\ldots,12\). Of 266,881 checks, the first order fails on 16,102 and the swap repairs every one.

```js
const pc=x=>{let z=0;for(;x;x&=x-1)z++;return z;};
function path(A,B,C,D) {
 const l=A&B,m=B&C,n=C&D;
 for(let i=l;i;i&=i-1){
  const x=i&-i;
  for(let j=m&~x;j;j&=j-1){const y=j&-j;if(n&~(x|y))return true;}
 }
 return false;
}
let checks=0,swaps=0;
function audit(U,W,Z,V){
 if(!path(U,W,Z,V)){swaps++;if(!path(U,Z,W,V))throw Error("both routed paths fail");}
 checks++;
}
for(let k=3;k<=4;k++){
 const L=Array.from({length:1<<(2*k-2)},(_,x)=>x).filter(x=>pc(x)>=k);
 for(const u of L)for(const v of L)for(const w of L)for(const z of L)audit(u,w,z,v);
}
let seed=31;
function rand(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n;}
for(let k=5;k<=12;k++){
 const t=2*k-2;
 const mask=()=>{let z=0,m=k+rand(t-k+1);while(pc(z)<m)z|=1<<rand(t);return z;};
 function perm(l){const z=[...l];for(let i=z.length-1;i;i--){const j=rand(i+1);[z[i],z[j]]=[z[j],z[i]];}return z;}
 for(let j=0;j<2000;j++){
   audit(mask(),mask(),mask(),mask());
   const p=perm(Array.from({length:t},(_,i)=>i)),A=p.slice(0,k).reduce((z,i)=>z|1<<i,0),
     B=p.slice(k-2).reduce((z,i)=>z|1<<i,0);audit(A,B,A,B);
 }
}
return {checks,swaps};
```
