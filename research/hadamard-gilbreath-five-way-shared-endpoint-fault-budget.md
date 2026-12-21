# Seven reads for one shared endpoint fault in the five-way register

In the [five-path wheel fiber](https://github.com/eliottcassidy2000/math/blob/be889ae7313cd9d565c917dbe1e91771880745a1/research/hadamard-gilbreath-wheel1155-first-primitive-five-global-phase.md), a secant measures a difference of two named cumulative offsets. The [independent secant-error result](https://github.com/eliottcassidy2000/math/blob/aa9bb465cf6d3cc246aa0cd4c1328152f41bfb24/research/shannon-gilbreath-five-way-secants-exact-fault-frontier.md) does not apply if one physical endpoint value is wrong in all secants that use it.

Here a named endpoint, or a **direct independently measured** named gap, may be wrong. There is at most one such physical fault in total. A corrupt endpoint changes all incident secants consistently, but does not change any direct gap sensor. No direct gap is reread. Fixed banks mixing secants and these independent gap sensors have optimum **seven** reports. If every gap is instead inferred from the same endpoint values, recovery is impossible even reading all secants.

Use P_0=0 and P_13=38 in half-span coordinates, and g_i=P_i−P_(i−1). Two product paths that differ on the first switch differ at just endpoint P_1, and at just direct gaps g_1,g_2. The second switch similarly differs at just P_7 and g_7,g_8. For either pair all secant discrepancies can be erased by corrupting its single endpoint in one candidate. If at most one of its two gap sensors is present, the other candidate can corrupt that gap to produce the same data. Thus every working bank must read g_1,g_2,g_7,g_8.

The bypass and the product path 5334353313212 agree on all four of those mandatory gaps. If only six reports are available, the two remaining reports cannot separate them: a further gap discrepancy costs one physical fault, and a secant discrepancy can be eliminated by changing one of its endpoints. More explicitly, for two secants, their graph is either disjoint edges or a path of length two, and the two endpoint tables can match after at most two coordinate changes in total, one per candidate. For a two-edge path, match the potential difference at the middle vertex by changing the two leaves, or, if a leaf is pinned, match at that pinned leaf and change the other vertices as needed. If both leaves are pinned they already agree, so changing the center alone suffices. The same reasoning covers a mixed gap and secant and two direct gaps. This is a fixed-bank lower bound.

For equality add the three secants (1,7), (0,3) and (4,13). Their endpoint sets are disjoint, so no one physical fault can affect two of the seven reports. Two different product paths differ on at least two mandatory gaps and on the (1,7) secant if they differ on one switch; if they differ on both switches, they already differ on four mandatory gaps. The bypass differs from every product path on all three chosen secants. Thus the seven received values have ordinary distance at least three, enough to correct one report, which these disjoint measurements turn into correction of one physical fault.

```js
const A=["3534351513212","3534353313212","5312313353432","5334351513212","5334353313212"];
const V=A.map(w=>{let p=[0];for(let g of w)p.push(p.at(-1)+Number(g));return p;});
const R=V.map(p=>[...([1,2,7,8].map(i=>p[i]-p[i-1])), p[7]-p[1],p[3]-p[0],p[13]-p[4]]);
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)if(R[i].filter((x,k)=>x!==R[j][k]).length<3)throw Error("distance");
```
