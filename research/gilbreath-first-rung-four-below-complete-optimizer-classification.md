# Four below a triangular shore size: complete first-rung optimizer shapes

For two equal even shores of size s=k(k+1)−4, k≥5, the unrestricted first-rung optimum is s²−binom(k,2)+2 by [Euler's value theorem](https://github.com/eliottcassidy2000/math/blob/beee2be8f0e98dd3590f6c84212a133bf54f370b/research/gilbreath-first-balanced-cross-rung-unrestricted-exact.md). Here are **all** its optimizers, up to exchanging shores. Their cross counts are
```
s, s+2, s+4, and 3s−4k+6.
```

**Correction to the dense description.** The [two-hub construction](https://github.com/eliottcassidy2000/math/blob/2ac1621a3bff437dbed255ec593d407b12a2fba6/research/gilbreath-first-rung-two-hub-dense-optimal-family.md) as written includes the internal edge joining the hubs. That bank is one read above optimum: at s=16 it has 38 crosses and 253 reads. **Omit the hub edge**. The same crosses then give 252 reads, and all relevant cuts still pass. The corrected dense family enters the exhaustive classification below.

## The two types, with the small-shore exceptions separated

**Sparse types.** Pick k centers in A. The only omissions on A lie between the centers; of the center clique retain an arbitrary graph W of size 2−d, d∈{0,1,2}. On B omit any d-edge graph J. Every cross touches a center. Select any simple cross graph with
```
c(x)=k+1−deg_W(x) on a center x,     c(y)=1+deg_J(y) on B.
```
These banks use s+2d crosses. Such allocations always exist: first place the at most four nonunit B degrees on arbitrary distinct centers per B site, then partition the remaining ordinary leaves according to the residual center degrees.

**Dense type.** Put b=k−2 and L=s−b. The A shore has two hubs which are **not adjacent internally**. The remaining s−2 sites form a clique, and the hubs retain exactly b internal neighbors each, in disjoint named groups P,Q. B has a marked b-set C with its internal clique omitted and no other omissions. Both hubs join all L unmarked B sites. A sites retained by neither hub internally form W_0, of size b(k+1); partition W_0 into b named groups of k+1, one for each marked B site, and connect only those cross pairs. The bank has 2L+b(k+1)=3s−4k+6 crosses and 2(L−1)−1+binom(b,2) internal omissions (the missing hub pair is counted only once). Thus its total is s²−binom(k,2)+2, as required.

At k=4 there are two extra types, classified in the final section. In particular the optimal cross counts at sixteen-site shores are **every even number from 16 through 50**.

## Why there are no other types at k≥5

Write c for cross degree, u for internal omission degree, and d_net=c−u. The shore minima i≤0 and j=1−i≥1 must sum to one; otherwise average net degree already costs at least s². Set e=d_net minus its shore minimum. Optimality gives Σe=2k. Use Euler's cover of all high sites e≥2 and the smaller shore's e=1 class. If its size is a+b, the lower inequality s≤(a+b)(a+b−1)+2k forces a+b=k for k≥4. Consequently all high marks are exactly two and the two unit classes have the same size.

Write ℓ for the residual e outside the cover (the unselected unit class), H for selected-to-selected crosses, D_00 for omissions joining two unselected sites, and F for the number of edges in the two selected cliques **not** omitted. The equality behind the degree bound is
```
2 = G+H+ℓ+D_00+F,       G=ab−ai−bj≥0.
```
Indeed the selected-minus-unselected degree identity has precisely these five nonnegative slack terms. As every unselected B site of net degree j must fit its cross neighbors inside the a selected A vertices, j≤a. When b≥a, G=a(a−1)+(b−a)(a−j); when b<a, G=b(a−1)+(a−b)(j−1). Thus at k≥5 either b=0, a=1, or a=2≤b. In the first two cases j=1. In the last case G=2 and j=2. This separates the three possibilities before considering the name of any edge.

**b=0.** Here a=k and all B lies outside the cover. A unit-marked selected A site would have net degree one and could cross only to the ℓ unit-marked B sites. Its missing internal degree would then be at most ℓ−1, forcing at least k−ℓ edges of the selected clique to be retained, contrary to F+ℓ≤2. Thus ℓ=0. The unselected A sites have zero net and cross degree and hence no internal omissions. All B have net degree one. It follows that D_00=d counts all B omissions and F=2−d. This gives exactly the sparse families.

**a=1.** Give the sole selected A site name x. Every unselected B can cross only to x. Therefore it has net degree one, one cross, and no omissions. If ℓ>0 its unit class must be selected on B and unselected on A. There are at least b−H selected B sites z not adjacent to x. The cut consisting of x with the B cosingleton missing z requires
```
2D_00+ℓ ≥ c(z)+u(z)+1 = 2u(z)+1+e(z)+1.
```
To see this equality in the bookkeeping, all crosses not incident to x leave unselected A sites and their total is u(x)+2D_00+ℓ; subtract the crosses to z. With ℓ=2 the left side is at most two, too small. With ℓ=1 it is at most three, forcing every such z to be the single unit-marked B site; there are at least two such z. With ℓ=0 the bound forces D_00=2, hence H=F=0; all selected B sites then omit their entire marked clique and have positive omission degree, contradiction.

**a=2.** Now G=2 exhausts the slack. All B outside the cover have net degree j=2 and cross degree at most two, so both hubs are their cross neighbors and they omit no internal edges. A's hubs have net degree i+2=1, giving internal omission degree L−1 each. Their mutual edge is omitted (F=0); each therefore retains exactly b of the ordinary A sites. No ordinary A site retains both hub edges, since it has net degree −1 and would then have omission degree zero. Thus the two retained groups are disjoint; their members have no cross edges, and every other ordinary A site has exactly one. The marked B sites have net degree 4 and omit their b−1 edges inside C, hence cross degree b+3=k+1. This forces precisely the dense family.

## Sufficiency for actual odd–odd cuts

**Sparse banks.** Every mixed two-site cut passes by the net degrees just given. For the opposite singleton orientation, the cross count is at least s−(k+1)−3, while the deficit from the internal cut is at most k+2. The former exceeds or equals the latter for k≥4. If at least one shore has three or more sites on both sides, the complete-shore internal contribution is at least (s−1)+3(s−3), and subtracting even all internal omissions, at most binom(k,2)+2, suffices. These are all odd–odd cuts.

**Dense banks.** The new net degrees in order hubs, ordinary A, unmarked B, marked B are 1,−1,2,4. All mixed pairs sum at least one and queried cross pairs at least three. Opposite singleton cuts pass because the maxima of c+u on A and B are 2L−1 and 2k−2, their sum plus one is 2s+2, and X≥2s+2. If B has at least three sites on both sides, its internal cut alone is ≥3(s−3)−binom(b,2)≥2s−1.

Otherwise B contributes at least s−b internally. Work up to simultaneous complement, with w≤(s−2)/2 ordinary A sites on the chosen side. If w≥2 the ordinary clique contributes ≥2(s−4) by itself. If w=0 the chosen side on A is a singleton hub. If w=1, the A side is a singleton or two hubs and one ordinary site. In the latter case the internal A contribution is at least s−3+2b−1, enough when b≥3. When b=2, add one cross: if B chooses a singleton a chosen hub sees an unchosen unmarked B site, while if B chooses a cosingleton at least one chosen marked B site has an unchosen W_0 leaf. No part of these large-cut checks uses an internal edge between the hubs.

## The exceptional 16-site shores: all even cross counts 16 through 50

At s=16 the two extra cases from G=2 admit exact degree descriptions. They are included below; with the sparse and repaired dense families, this completes the classification at s=16 also. In either extra case i=0,j=1, H=ℓ=D_00=F=0. Thus the selected internal cliques are omitted, all ordinary sites on either shore form a clique, and no cross joins two sites both selected or both ordinary.

**Two selected sites on each shore.** On B, omit q₁,q₂ ordinary incidences at the two marked sites, with disjoint ordinary endpoints, and put Q=q₁+q₂≤14. On A, omit p₁,p₂ ordinary incidences at the hubs, allowing common ordinary endpoints. Their total is P=8+Q. Choose any simple cross assignment with the following degrees:

| Site | Cross degree |
|---|---:|
| A hub i | 3+p_i |
| B hub j | 4+q_j |
| A ordinary | number of its two A-hub omissions |
| B ordinary | one plus number of its two B-hub omissions |

Impose p_i+q_j≤Q+6 for all i,j. These are exactly the opposite singleton constraints for two hubs, because X=22+2Q. The opposite singleton constraints with at least one ordinary vertex follow from these inequalities and the table. Mixed singletons follow from the net degrees. There are no further restrictions from large cuts (proof below).

**Three selected on A, one on B.** Let the marked B site omit Q ordinary incidences. Pick P=Q+3 distinct ordinary A sites, each omitting exactly one hub edge. Let p_i count those assigned to hub i and require p_i≤4, giving Q≤9. The marked B site joins exactly these P ordinary A sites; distribute the 15+Q B-ordinary cross incidences among A hubs of degrees 4+p_i, with each B ordinary vertex having one or two distinct hub neighbors according to whether its marked B edge is present or omitted. Here X=18+2Q. The opposite singleton constraint between a hub and the B mark gives precisely p_i≤4; the other singleton tests are weaker.

**Larger cuts are automatic in these two cases.** For an A singleton x and a B subset T of size 3 through 13, the total cut size equals
```
15+d_net(x) + |T|(16−|T|) + Σ_T d_net + 2e_(omitted B)(T) − 2e_cross(x,T).
```
The lower bound 15+d_net(x)+|T|(15−|T|), from d_net≥1 on B, suffices. The ordinary-clique bounds next cover either orientation of a B singleton. Thus complementing the full cut, we may let w be the number of ordinary A sites on the chosen side and w at most half of their count.

With three A hubs every non-singleton odd A split has internal cut at least 26. If w≥3 use the ordinary 13-clique. If w=2 add the edges from one chosen hub (internal degree ≥9) to the unchosen ordinary sites. If w=1 and two hubs are chosen count their edges to the rest of the ordinary clique. At w=0 all three hubs are chosen, and each ordinary site retains at least two hub edges. The B internal cut is at least 15−Q≥6, giving the result.

With two A hubs, if w≥3 the 14-clique suffices. At w=2 one hub is selected, so the A internal count is at least 24+1: each hub c=3+p_i≤14 implies p_i≤11. The B internal count is at least 14−max(q_j)≥5, since max(q_j)≤Q+6−max(p_i)≤floor(Q/2)+2≤9. A shortfall occurs only when max(q_j)=9. Then Q=14, so every B ordinary site crosses to both A hubs and a B singleton or cosingleton supplies the missing cross (a larger B split already supplies ample internal reads).

It remains w=1 with both A hubs chosen, so the selected A side has three sites. Put η for the number of retained hub edges from the one chosen ordinary A site; d_net=0 there makes its cross degree 2−η. Its A side contributes 33−Q−η internally. If the smaller side in B has size at least three, B provides at least 39−(Q+1)≥24 internally. If B is a chosen singleton, the A hubs send at least 12+Q crosses to the other side. If B is a chosen cosingleton missing an ordinary site, the B marked sites send at least 6+Q crosses to unchosen A ordinary vertices. These pass. If B is a cosingleton missing marked site j, the other mark sends at least 4+Q−q_j−ξ such crosses, where ξ is its edge to the chosen A ordinary site. Because η+ξ≤2, adding the B internal count 14−q_j gives at least 49−2q_j≥31. This completes the full-cut checks, including cuts not used in the lower bound.

Every Q=0,...,14 occurs in the two-hub case with j=1: take q_j as equal as possible and p_i as equal as possible with P=8+Q. They meet p_i+q_j≤Q+6. Cross edges from A hubs to B ordinary can be assigned since the Q degree-two sites take both hubs, leaving only singletons and Q≤3+p_i≤14. To arrange the other block choose overlap max(0,P−14) between the two omission subsets of ordinary A. These double sites take both B hubs, and the remaining degree-one sites fill the residual hub degrees 4+q_j. Thus X=22,24,...,50 all occur. The sparse families supply 16,18,20; the other two types add no cross counts outside this list. In particular the 50-cross example still has only 252 total reads.


## Independent grouped exact check at s=16

For the 50-cross example, take twin classes of sizes (1,1,8,3,3 | 1,1,7,7), with A's three ordinary classes respectively missing both hub incidences, only the first, and only the second. B's ordinary classes omit their respective marked neighbors. For the 38-cross bank use (1,1,2,2,5,5 | 1,1,14). Enumerate the number of chosen vertices in each class. A complete link between classes of sizes i,j with selected multiplicities x,y contributes x(j−y)+y(i−x) to the cut. A clique contributes x(i−x). Filter odd totals on both shores. There are 36,864 relevant grouped cuts for the 50-cross bank and 19,440 for the 38-cross bank. The minimum is 31 in both cases. The repaired banks each have 252 reads; adding xy back to the second gives 253. This is a finite replay of the two extremal cross-count witnesses, separate from the proof of classification.

```js
const pairs=(S,skip=[])=>S.flatMap((v,i)=>S.slice(i+1).filter(w=>!skip.some(([a,b])=>a===v&&b===w)).map(w=>[v,w]));
function run(sz,A,L,C){
  const E=new Set(L.map(([a,b])=>[Math.min(a,b),Math.max(a,b)].join())), K=new Set(C);
  const cost=sz.reduce((s,n,i)=>s+(K.has(i)?n*(n-1)/2:0),0)+L.reduce((s,[i,j])=>s+sz[i]*sz[j],0);
  const cross=L.filter(([i,j])=>i<A&&j>=A).reduce((s,[i,j])=>s+sz[i]*sz[j],0);
  let n=0,m=Infinity;
  function walk(i,S,a,b,w){
    if(i===sz.length){if(a%2&&b%2){n++;m=Math.min(m,w)}return;}
    const q=sz[i];
    for(let x=0;x<=q;x++){
      let d=w+(K.has(i)?x*(q-x):0);
      for(let j=0;j<i;j++)if(E.has([j,i].join()))d+=x*(sz[j]-S[j])+S[j]*(q-x);
      S.push(x);walk(i+1,S,a+(i<A?x:0),b+(i<A?0:x),d);S.pop();
    }
  }
  walk(0,[],0,0,0);return [cost,cross,m,n];
}
const A=[1,1,8,3,3,1,1,7,7], E=[...pairs([2,3,4]),[0,4],[1,3],...pairs([5,6,7,8],[[5,6],[5,7],[6,8]]),[0,7],[0,8],[1,7],[1,8],[2,5],[2,6],[3,5],[4,6]];
const B=[1,1,2,2,5,5,1,1,14], F=[...pairs([2,3,4,5]),[0,2],[1,3],[6,8],[7,8],[0,8],[1,8],[4,6],[5,7]];
const ans=[run(A,5,E,[2,3,4,7,8]),run(B,6,F,[2,3,4,5,8]),run(B,6,[...F,[0,1]],[2,3,4,5,8])];
if(String(ans)!=="252,50,31,36864,252,38,31,19440,253,38,31,19440")throw Error(String(ans));
```

## Archive draws

- [Hafner-hole pair cancellation](https://github.com/eliottcassidy2000/math/commit/ce0752fffacf0031c68325e97038fce3c835c7b6) recovers a hidden switch chart from a full paired cancellation. Here the two units of cover slack select one of two physical geometries before individual adjacency is counted.
- [Knight-hub chess history registers](https://github.com/eliottcassidy2000/math/commit/2160c5798d913163388b0994f1fa992aad50a32a) separate the current observable from its history through named hubs. Here the same numerical optimum hides very different amounts of seam incidence.
- [Characteristic-two elliptic-quadric repair](https://github.com/eliottcassidy2000/math/commit/439397f3482aeddfb2ea24cad598fb73a6e79fc7) distinguishes paired constraints by whether their joining line is exterior, secant, or tangent. Here the distinction is the single edge *between* the hubs; including it changes the optimum count without changing the cross topology.

This is a finite pair-read classification, not a solution of Gilbreath's prime conjecture.
