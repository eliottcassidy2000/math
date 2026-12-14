# Sharp equal-fiber crown lifts at book cap t−2

The [three-fiber construction](https://github.com/eliottcassidy2000/abstract-structures/blob/af1999b96cd0283b0590cc3dd30dc0f680743c42/abstract-concepts/single-page-triple-lift-local-mask-945.md) has 21 edges per old page at cap two. At four fibers' labels there is a different optimal mask, with every edge saturated. The generalization below is in the local template, not in the unrestricted extremal question of [Erdős #600](https://www.erdosproblems.com/600).

**Local theorem.** For integer t≥4 a tripartite graph with t vertices per part and at most t−2 triangles per edge has at most \(3t(t-1)\) edges, even when zero-page edges are allowed. The bound is attained by putting matched labels on the three parts and keeping precisely the edges whose endpoints have unequal labels. Each retained edge has exactly t−2 common neighbors in the third part.

To prove the upper bound, assume at most 3t−1 of the 3t² potential edges are missing. Choose a pair of parts B,C with the fewest missing cross edges, say k≤t−1. Fix a vertex a of the remaining part A, and write \(B_a=N(a)\cap B, C_a=N(a)\cap C\). If \(B_a=B\), every c in \(C_a\) must miss at least two edges to B, because ac has at most t−2 pages. The same holds with B,C swapped. In particular t−2 neighbors on one side and t on the other are already impossible, since \(2(t-2)>t-1\) for t≥4. Thus each a has at most 2t−2 neighbors across the two parts; equality requires t−1 on each side.

For such an equality vertex a, every c in \(C_a\) must miss at least one neighbor in \(B_a\), and every b in \(B_a\) must miss at least one in \(C_a\). The whole B–C block must therefore have k=t−1 missing edges, exactly a perfect matching of \(B_a\) to \(C_a\). If there is no equality vertex, the A-side blocks alone have at least 3t missing edges. Otherwise k=t−1, and the assumed total of at most 3t−1 forces equality at **every** a. Their two neighbor sets must be identical, namely the endpoints of the unique missing-edge matching in the B–C block. There is a retained B–C edge between those endpoint sets (each has t−1≥3 members and only a matching is omitted); it then sees all t vertices of A. Contradiction.

**Rigidity.** For t≥5 the optimum is unique up to relabeling (the t=4 case is proved independently in the [four-fiber analysis](https://github.com/eliottcassidy2000/math/blob/422b14b35bff1732fb857782b1f8b9ba5a1c1f0d/research/erdos600_four_fiber_unique_two_page_mask_36_20261214.md)). At equality there are exactly 3t missing edges; again choose a B–C block with minimum k. If k=t−1, all but at most one a have the same equality neighbor sets from the upper-bound proof. A retained edge between those sets then gets at least t−1 pages, impossible. If k≤t−2, there are no equality vertices, so the only way to have just 3t missing is k=0 and every a has exactly 2t−3 neighbors. But B–C is then full: a with neighbors in both parts has at most t−2 in each, and a with just one part has at most t, both less than 2t−3 in total. Hence k=t and each block has exactly t holes. Against this hole budget, t neighbors in one opposite part and at least t−2 in the other remain impossible: the latter would force at least 2(t−2)>t holes. Thus vertices of A all have at most 2t−2 neighbors, with equality only at t−1 per part. The total missing count forces this equality at each vertex, and the same argument works in B,C. Each block's holes therefore form a perfect matching. If b and c have the same missing neighbor in A, then their edge would have t−1 pages were it present. This forces the three matchings to align in t disjoint missing triangles.

**Lift of actual one-page graphs.** If every edge of a base graph G lies in exactly one triangle, replace each vertex by t independent clones and replace each base edge by the crown mask on its two fibers. Every new triangle projects to the unique base triangle on a base edge. Every lifted edge accordingly has exactly t−2 pages. The lift is also the categorical product \(G\times K_t\), has \(t|V(G)|\) vertices and \(t(t-1)|E(G)|\) edges, and each clone of v has degree \((t-1)d_G(v)\). Thus, writing \(F_b(n)\) for the maximal number of edges under the cap of b pages per edge and the requirement of a page on each edge,
\[
 F_b((b+2)n)\ \ge\ (b+2)(b+1)\,F_1(n)\qquad (b\ge2).
\]
This is a change in order, not a same-order comparison of the extremal functions.

For the [135-edge, 27-vertex one-page Schläfli-complement base](https://github.com/eliottcassidy2000/math/blob/31c003e138f985af91507df6c05efdf228c4cb6c/research/erdos600-cap-one-equality-orders-and-schlafli-repair-obstruction.md), t=4 gives a 30-regular graph on 108 vertices with 1,620 edges and 1,080 triangles. Every edge has exactly two pages; 36 edges per old triangle is optimal among masks with four clones in each of its three parts. In contrast with the mixed 21-edge template, this has no one-page side to keep in a product: multiplying two t=4 lifts gives four ambient pages on every edge, so the [ambient-codegree screening rule](https://github.com/eliottcassidy2000/math/blob/4c1dc7262be41519d52f89ccf34b6b5a3caa285e/research/erdos600_single_page_lift_tensor_ambient_cutoff_20261214.md) deletes the entire product. An actual two-lift improvement would need a different choice or an interacting repair.

Small replay of the construction:

```js
for (let t=4;t<=15;t++) {
  const V=[...Array(3*t).keys()], A=(a,b)=>(a/t|0)!==(b/t|0)&&a%t!==b%t;
  let e=0;
  for(const a of V)for(const b of V)if(a<b&&A(a,b)){
    e++;
    if(V.filter(c=>A(a,c)&&A(b,c)).length!==t-2)throw Error("page count");
  }
  if(e!==3*t*(t-1))throw Error("edge count");
}
```
