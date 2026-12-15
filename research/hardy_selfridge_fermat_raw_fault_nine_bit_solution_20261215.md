# Nine pooled checks suffice for one wrong raw cell on the 576-phase clock

This closes the raw-cell question in the [Slack endpoint-potential reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1797294335817539). It is **not** the model of independent errors on returned frames. The 480 named off-tree cells are the data and the two phase marginals are trusted. A single raw corruption, if present, propagates consistently to every read that touches that cell. Extra XORs touch only the 96 forest cells.

Let the syndrome space be U⊕V⊕F₂ with U=V=F₂⁴, writing a vector as (u,v,b). Choose any partition of U into two 8-sets and likewise for V. In each block distinguish a hub row, and take the spanning tree of all its 16 edges together with the edge to column 0 for each of the other eight rows.

- In the first pair of blocks, give columns potentials (u,0,0), u∈U. In the two blocks give the eight ordinary rows potentials (0,v,0) from the respective 8-sets of V. In each give the hub row potential (0,0,1).
- In the second pair of blocks, give columns potentials (0,v,0), v∈V. Give ordinary rows potentials (u,0,1) from the respective 8-sets of U. In each give the hub row potential (0,0,0).

Every raw edge's signature is the sum of its endpoint potentials. The ordinary-row off-tree edges give exactly the 480 distinct nonzero signatures
```
(u,v,0) with u≠0, and (u,v,1) with v≠0.
```
All forest signatures are in their complement
```
(0,v,0) and (u,0,1),
```
each occurring exactly three times. This also places the zero signature on forest cells only. The two complementary column directions are essential to this construction; it evades the parallel-column rectangle obstruction.

## Realize the signatures as actual XORs

For each tree edge, put that cell in the check for each nonzero bit of its assigned signature. From the named data and trusted marginals reconstruct the unique candidate table by forest fill. On a raw forest fault that table is already correct and the residual check is simply the forest signature (possibly zero or colliding with another forest signature). On a raw data fault the reconstruction error follows one fundamental cycle. The residual check XORs the forest signatures on its unique tree path, telescoping the vertex potentials to exactly the data edge's signature. This is nonzero and unique, so correct that data bit and fill again. Thus all authoritative data are recovered, not necessarily the location of a harmless forest fault.

Eight check bits cannot give 480 distinct nonzero data signatures. The exact minimum in this systematic model is therefore **9 extra pooled checks**, or **489 reads** including the named data.

**Fan-in:** use the four u bits, four v bits, and the bit b+u₀ instead of b as the ninth coordinate. The eight ordinary coordinates each hit 8 of the 32 forest signatures, as does b+u₀. With multiplicity three, each XOR touches exactly **24** tree cells. This fan-in is best under an invertible change of the nine syndrome coordinates of this construction: each nonzero linear functional on that forest support hits at least eight distinct signatures. This is not a global lower bound on fan-in for every nine-check design.

## Exact finite replay

```js
const tree=new Map(), data=new Map();
for(let b=0;b<4;b++)for(let r=0;r<9;r++)for(let c=0;c<16;c++){
 const isU=b<2, z=8*(b%2)+r;
 const x=isU?(r===8?256+c:c+16*z):(r===8?16*c:256+z+16*c);
 const M=r===8||c===0?tree:data;
 M.set(x,(M.get(x)||0)+1);
}
if(data.size!==480||tree.size!==32||[...data].some(([x,v])=>x===0||v!==1||tree.has(x))||[...tree.values()].some(x=>x!==3))throw Error("packing");
const fan=Array(9).fill(0);
for(const [x,n] of tree){const y=x^((x&1)<<8); for(let j=0;j<9;j++)fan[j]+=n*(y>>j&1);}
if(fan.some(x=>x!==24))throw Error("fan-in");
```
