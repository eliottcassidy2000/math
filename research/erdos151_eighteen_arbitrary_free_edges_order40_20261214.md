# Erdős #151: eighteen arbitrarily placed free edges at order forty

**Theorem.** A graph with n≥40, maximum degree nine, and at most **18** edges in no triangle has a safe ten-set (one containing no ambient maximal clique of size at least two). No regularity or placement hypothesis is required. This strengthens the [17-edge common-extender swap](https://github.com/eliottcassidy2000/math/commit/99366aefd010ee3d95a85ca772a9036fe20b6bad). The conclusion is a safe set, not necessarily an extension of the entire old neighborhood. Unrestricted [Erdős #151](https://conjectures.io/problems/erdos151-erdos-151) remains open.

## The only two profiles left at 18 edges

Assume no safe ten-set. For each degree-nine center v use a ledger of exactly 30 exterior sites (possible since n≥40). Use the definitions from the common-extender proof: j is the number of isolated link sites, T is the active link of size t=9−j, b counts exceptional exterior sites with any free contact into the whole link, I counts those with no T contact, P counts those with one T contact, C counts ordinary sites seeing exactly one active edge (two T contacts), e is the link edge count, and Δ is the total deficiency on T. A clean ordinary site or a simple exceptional site can be sponsored by a parent a when all its retained T-neighbors are adjacent to a; the common-extender swap gives 2C+P≤(j+1)t. The incidence budget gives
```
C ≥ 3(30−b)−8t+2e+Δ+2(b−I)−P.
```
For j≥1, assigning each inactive exception to a free neighboring isolate gives I≤min(b,j²), since each group is independent and j+1 of them would extend T safely. Also b≤18−j, P≤b−I, and e≥ceil(t/2). The resulting minimum margins for 2C+P−(j+1)t at j=1,…,9 are
```
−2, 3, 0, 3, 22, 47, 70, 99, 126.
```
Thus the only possible marked centers have (j,b,I)=(1,17,1) or (3,15,9). In both cases j+b=18 exhausts the free-edge budget: each exceptional site has exactly one free crossing in the ledger, and no edge between exterior vertices can be free. An unmarked center already gives a safe set by the [single-center 18-edge theorem](https://github.com/eliottcassidy2000/math/commit/3653f6b088c08e1cab75693301f9aa95ca1e54a3). The two cases are contradictions below, not additional assumptions.

## One isolate: its spare degree vanishes

Let z be the isolate, and y the sole zero-T exception. The inequalities give
```
2C+P ≤ 16,   2C+P ≥ 30−P+2Δ+4(e−4).
```
Since P≤16, necessarily e=4, so T is a matching, and P≥14+2Δ.

At most seven of the P simple exceptions use a free edge to z, since z already sees v and y. Therefore at least seven simple exceptions use a free T-edge to their only active parent. These seven must mark distinct parents: two free mates at one parent are nonadjacent, and can be added together with y after deleting that parent and z. The possible edges to y are not free, and y sees no T site. The same exchange works with one free mate and one clean site using its parent: they are nonadjacent because a triangle would contradict the free parent edge. Thus every clean class must use an edge whose two endpoints are unmarked. There is no such edge, since at least seven of the eight active sites are marked. Hence C=0.

The original budget now reads 0=C≥15−P+Δ. If P were 16 then at least nine free mates would need distinct T parents, impossible. Hence P=15, Δ=0, and exactly seven simple exceptions have free edge to z. Together with v and y these give z degree nine, **all** its incident edges free. But at such a center the neighborhood has no active edge at all, and an ordinary outsider exists (at most 18−9 can be exceptional in a 30-site ledger). That outsider extends the neighborhood safely, contradiction.

## Three isolates: transfer to an active parent

Equality in the generic margin forces e=3, Δ=0, P=6 and C=9: the active link is a matching on six sites, each of ambient degree nine. Partition the nine zero-T exceptions by their unique free edges to isolates. Each group is independent, and no group can have four members (it would extend T safely). Hence all three groups have size three.

No simple exception x can have a nonfree edge to its sole active parent. Otherwise add x and one entire independent group of three to T. There is no triangle through these newcomers (the group has no T contacts, it is independent, and x has just one active neighbor), and no new edge is free. This is a safe ten-set. Thus all six simple exceptions must use their free edge to their active parent. Since the total free-edge budget is exhausted, the only free edges touching T are these six. Among the six full-degree active sites, either one receives none (the unmarked-center theorem applies), or each receives exactly one (the one-isolate result above applies at that new degree-nine center). Both contradict failure.

This closes the 18-edge case. The [dirty/shared boundary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/sparse-exception-charging/README.md) lesson is to transfer a saturated local deficit to a neighbor only after checking which marked edges actually survive the move. No graph census or claim of sharpness is used.

```js
const margins=[];
for(let j=1;j<=9;j++){
 const t=9-j,b=18-j,I=Math.min(b,j*j);
 margins.push(180-(j+15)*t+2*(t%2)-3*(b+I));
}
if(margins.join()!=="-2,3,0,3,22,47,70,99,126")throw Error("margins");
```
