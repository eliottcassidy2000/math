# All closing cut tests can pass without a Hamilton-cycle packet

The [shared closing transport](chanpak_endpoint_rotation_joint_gate_20261214.md) has uniform marginals C. The [cut enhancement](https://github.com/eliottcassidy2000/abstract-structures/blob/6a29374a27a43cfac5999dd28d0ffb084cce2ebf/cards/marked-ray-escape/chanpak-endpoint-cycle-budget-subsets.md) requires at least C units across every nontrivial directed cut, and at C=1 that enforces exactly one spanning cycle. The cut is not sufficient from C=2 onward, even on orientable support in a tournament. There are examples at every order n≥6 and every integral C≥2.

On labels 0,...,5 use the permutations as lists of destinations:
```
P = (5,2,0,4,1,3)
Q = (3,0,4,1,5,2)
```
P is the spanning directed cycle (0,5,3,4,1,2); Q is the union of (0,3,1) and (2,4,5). Their joint support has no loops or antiparallel pair and extends to a tournament orientation. Use the weighted adjacency (C−1)P+Q, or its transpose if rows are starts and columns are ends of closing paths. Marginals are C. If Q crosses a cut, P also crosses and the outward mass is at least C. If Q does not cross, that cut separates its two triangles; P crosses three times in each direction, giving 3(C−1)≥C. Inbound mass is identical by balance.

Nevertheless any permutation packet supported by this matrix must be P or Q. View the support as a degree-two bipartite graph between its six row and six column names. Its alternating components are the cycles of P^{-1}Q, and here there is only one: (0,5,1,2,3,4). There are exactly two perfect matchings, obtained by choosing one of the two alternating colors. Every decomposition into permutation packets therefore uses Q once (its edges must be accounted for), and Q is not a Hamilton cycle. This works even if repeated Hamilton packets were allowed, which is weaker than counting distinct physical Hamilton cycles.

For any larger n, split one vertex into a directed chain, move all its old incoming mass to the first vertex and all outgoing mass to the last, and give the new internal arcs weight C. The extended support is still orientable. A cut splitting the chain crosses a weight-C chain edge in at least one direction, hence in both directions by total balance; other cuts contract to an old cut. Every supported Hamilton packet must use the whole traversed chain, by the unique successor and predecessor along it. Contraction would decompose the original impostor, a contradiction.

The proof isolates a new structural register: integral margins and every cut determine feasible *flows*, but forgetting the alternative matchings' cycle types loses the packet decomposition. The marked [Golay winding read](https://github.com/eliottcassidy2000/math/commit/c9647b290e026bd03afc2dfeffc7337276f3d98b) similarly distinguishes one complete circuit from a disconnected closure; [Darby's two cones](https://github.com/eliottcassidy2000/math/commit/cab6bef115d3be713f236de2e5d591246b8f83bf) motivate requiring the same joint witness rather than compatible-looking local ones; the [Petersen cuff double](https://github.com/eliottcassidy2000/math/commit/12990671b75180477e70756b43697d6f270bbebd) distinguishes the marked cycle covering from its compressed boundary. This is a necessary-test separation, not a result about attainable unmarked Chan–Pak counts.

```js
const P=[5,2,0,4,1,3],Q=[3,0,4,1,5,2],n=6;
for(let i=0;i<n;i++)for(const j of [P[i],Q[i]])if(i===j||[P[j],Q[j]].includes(i))throw Error("orientation");
for(let s=1;s<63;s++){
 const cut=(p)=>p.reduce((v,j,i)=>v+((s>>i&1)&&!(s>>j&1)?1:0),0);
 if(cut(P)+cut(Q)<2)throw Error("cut");
}
const M=[];
for(let x=0;x<64;x++){
 const p=P.map((j,i)=>x>>i&1?Q[i]:j);if(new Set(p).size===n)M.push(x);
}
if(String(M)!=="0,63")throw Error("matching");
console.log({cuts:62,permutationPackets:M});
```
