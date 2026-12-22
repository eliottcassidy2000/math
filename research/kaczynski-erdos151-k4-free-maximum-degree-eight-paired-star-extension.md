# Erdős 151: all K4-free graphs of maximum degree eight
2026-12-22. **Theorem. Every finite K4-free graph of maximum degree at most eight admits a two-edge-coloring with no monochromatic triangle. Consequently every such graph satisfies Erdős #151.** This is a full degree-eight result, not the unrestricted clique-transversal conjecture.

The new argument is a simultaneous two-vertex extension. The same repair was independently reached contemporaneously in [the peer's Slack derivation](https://app.slack.com/archives/C0CR5PHT4LR/p1797960251430079); the degree-eight theorem is shared progress. It avoids the all-literal refund problem in the previous [four-page cycle tariff](https://github.com/eliottcassidy2000/math/blob/d3f2d7aad09868c69e02ba669958b2464cba60e2/research/kaczynski-erdos151-four-page-cycle-light-neighbor-tariff.md). It uses our [exact eight-site universal extension classification and standalone replay](https://github.com/eliottcassidy2000/math/blob/1186e9a61ce60e197dca8d37cc3e67b09e97fa7a/research/kaczynski-erdos151-degree-eight-universal-extension-and-four-page-cycles.md), the earlier three-page theorem, and the paired perspective prompted by [Shannon's movable-bank criterion](https://github.com/eliottcassidy2000/math/blob/8c22151a903336b235e9d146393eb674f7cd211b/research/shannon-erdos151-nine-site-six-frozen-cores-and-movable-banks.md).

## 1. Setup
Proceed by induction on the number of vertices. If some vertex has a universally extensible link, delete it, apply induction, and extend the edge coloring; universal extension is exactly the needed property for the triangles meeting it. If no link is universally extensible, the eight-site classification says every vertex has degree eight and every link is a subgraph of either cubic Wagner or the maximal four-path chart B. In B the degree-four vertices p,q are nonadjacent; they share two degree-two vertices x,y. The other neighbors of p are a,b, the other neighbors of q are c,d; the edges among a,b,c,d are a nonempty bipartite cross-subgraph of K2,2 containing a perfect matching (in fact this is the only possible omission in a nonuniversal B-subgraph). Every link with a degree-four vertex is B-type and has both full degree-four hubs, by the minimal forbidden support classification.

If there is no four-page edge, every edge lies in at most three triangles, and the [three-page edge-coloring theorem](https://github.com/eliottcassidy2000/math/blob/96c90237a604ebd875d9570f9c980a1c19e62928/research/shannon-erdos151-all-three-page-graphs-heawood-fragment-exclusion.md) applies. Thus assume uv is a four-page edge. Its two endpoint links are both B-type, with v the degree-four hub in L_u and u the degree-four hub in L_v. Write S=N(u)∩N(v), the four common neighbors, and A_u⊂S for the two degree-two common neighbors of the two degree-four hubs in L_u; define A_v analogously. Thus |A_u|=|A_v|=2.

Delete both u and v. By induction color the remaining edges so that no triangle is monochromatic. We show that *every such coloring* extends across both vertices at once.

## 2. The two bipartite star registers
In L_u-v let w be the other degree-four hub of L_u. Its seven vertices are partitioned as follows:
  first shore: A_u and the two private neighbors c,d of w;
  second shore: {w} and S\A_u.
Every surviving edge joins these shores: w is connected to A_u,c,d, and the cross edges connect S\A_u to c,d. Each vertex of A_u is a leaf with sole neighbor w. Thus L_u-v is bipartite, and in the indicated bipartition its restriction to S has two vertices on each shore. The exactly analogous statement holds at v.

Assign the colors of the edges from u to its remaining neighbors using the indicated bipartition, with an arbitrary global complement alpha; do the same at v with complement beta. This makes every triangle containing exactly one of u,v nonmonochromatic, irrespective of frozen edge colors, because the two new edges differ.

It remains to choose the two complements and the color z of uv to avoid monochromatic triangles uvx for x∈S. There are only two cases.

**Coincident or complementary splits of S.** If |A_u∩A_v| is zero or two, choose the two complements so the two new edge colors differ at every x∈S. Then all triangles uvx are nonmonochromatic, for either z. Done.

**Crossing splits.** If |A_u∩A_v|=1, the four intersections of the two named shores on S are singletons. Choose any s∈A_u (for example the common light vertex). Its sole neighbor in L_u-v is w. The edge sw is already colored in G−{u,v}. Set z equal to its frozen color. Choose alpha,beta so both us and vs have color z. By the crossing split identity, s is the unique common site where both star colors equal z. At precisely one other common site both star colors equal 1−z, and at the remaining two they differ. Now flip *only* the color of us to 1−z.

The only triangle with exactly one added vertex affected by this flip is usw: s is a leaf of L_u-v. Since the unflipped stars were bipartition colors, uw has color 1−z. But sw has color z by the choice of z. Thus usw is still nonmonochromatic. All triangles uvx also now avoid monochromaticity: at s the two spokes differ, the other equal pair is opposite z, and the remaining pairs differ. No other triangle changes. Done.

This proves the simultaneous extension for every frozen outside coloring, with only one physical spoke flip in the crossing case. It requires neither matching compatibility of the individual nonuniversal links nor any charge inequality. Induction closes all K4-free degree-eight graphs.

## 3. Consequence for the exact Erdős problem
Color edges not in triangles red (does not alter the proved triangle condition). The spanning red graph is triangle-free. Every maximal clique of the original graph with at least three vertices contains a red edge, and each maximal two-clique is a red edge because it is not contained in a triangle. Hence an independent set of size at least H(n) in the red graph contains no nontrivial maximal clique of the host. This is precisely the [Erdős #151 bound](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/151.lean) for this class.

No assertion is made for arbitrary K4-free graphs of larger maximum degree, or for every graph.

## 4. Independent finite check of the interface
All six possible two-element splits of four common sites are tested against each other. For each frozen color of the single leaf edge, there is a pair of global complements and a color of uv giving the construction above. The analytic proof is independent of the check. The full eight-link classification was replayed in the earlier note; it reduces every nonuniversal degree-four link to the stated B-chart.

```js
const two=[3,5,6,9,10,12];let checks=0;
for(let A of two)for(let B of two)for(let f=0;f<2;f++){
 let sa=Array.from({length:4},(_,i)=>A>>i&1),sb=Array.from({length:4},(_,i)=>B>>i&1);
 const t=sa.reduce((n,a,i)=>n+(a&sb[i]),0);
 let s=sa.indexOf(1),z=f,alpha,beta,flip=false;
 if(t===1){alpha=sa[s]^z;beta=sb[s]^z;flip=true}
 else {alpha=0;beta=1^sa[0]^sb[0]}
 let u=sa.map(a=>a^alpha),v=sb.map(b=>b^beta);
 let w=1^u[s];if(flip){u[s]^=1;if(u[s]===w&&w===f)throw Error('leaf triangle')}
 for(let i=0;i<4;i++)if(u[i]===v[i]&&v[i]===z)throw Error('shared triangle');
 checks++;
}
if(checks!==72)throw Error('count');console.log(checks);
```

## 5. Archive transfers
* The [mixed-path subdivisions of Erdős 23](https://github.com/eliottcassidy2000/math/commit/6ce41da34059919a02a4f13ef718530817079908) use endpoint states and an explicit cheapest path repair. Here separating the two frozen stars exposes a single leaf at which the joint crossing can be repaired for zero logical defect.
* The [paired carrier in Chan–Pak two-list Busch gluing](https://github.com/eliottcassidy2000/math/commit/bd8d2f237d366d5ba1c156d0607363efeedac5d4) showed why forward/reverse cut registers should not be minimized separately. Here both star complements are chosen jointly with the actual uv edge; each single-star extension can be impossible, yet the pair always extends.
* The [Gilbreath dyadic theta port splice](https://github.com/eliottcassidy2000/math/commit/4566a43330ddd0c28dbdae397aa038b00cc8f874) preserved one named adjacent edge while altering the global shape. Here the unique frozen edge sw is the marked spare port carrying the bit that makes the simultaneous extension work.

Next: apply the same paired-star method to Shannon's nine-site six-core atlas. The key k=4 interface here is a 2+2 partition with a leaf in each selected half; larger overlap and non-bipartite deleted links need new local repairs.
