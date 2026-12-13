# Exact direct-edge banks for transverse seam edits

This closes the fixed-bank recovery bracket in [Ramanujan's direct probe note](https://github.com/eliottcassidy2000/math/blob/1c29d647425ef6b2bff51c03de940417ab81ed54/research/ramanujan_additive_seam_direct_edge_detection_banks_20261213.md). The optimal fixed number of direct edge reads to recover one transverse edit (or identify the unchanged baseline) is exactly **ceil(12q/7)** on q=2^n rows with a known marked eight-flat optimum. The identical bound is optimal to detect any nonempty set of up to two transverse edits. Here a transverse edit is a nonzero form on the quotient V/K≅F₂³, extended by zero on K. This is not the two-cheap-edit problem and not an adaptive recovery theorem. Algebraically the probe result works for n≥3; interpreting the edit as the third attainable unrestricted cost uses the range of the separate third-cost theorem.

## Lower bound and shared-edge equivalence

A local star must span the three quotient directions, including in a recovery bank. Two different edit rows share at most their mutual queried edge. Thus a collision between nonzero signatures at two rows occurs exactly when both signatures consist of that one edge. Such a collision is also exactly the condition that the two edits cancel entirely when applied together. Once each row is distinguishable by its local basis, detecting all sets of one or two edits and recovering a single edit from its signature are equivalent.

In particular degree-three vertices form an independent set: at any such row, each local axis can be the unique changed edge of a form, including an edge joining it to another degree-three row. If there are A degree-three vertices and E queries, 2E≥4q−A and E≥3A. Combining gives E≥12q/7. For detection versus the baseline the same bound also holds for deterministic adaptive algorithms: their all-unchanged branch is itself a valid fixed bank. This does not give a lower bound for adaptive single-edit recovery, which has a different promise.

## A local design that attains the bound

Use a coloring by the eight quotient values; multiple rows of one color can be assigned distinct kernel coordinates arbitrarily. In each gadget below, the low rows have three incident quotient directions forming a basis. The high rows have four nonzero distinct directions whose XOR is zero and whose span has rank three. Therefore every nonzero high-star signature is even and nonempty, while low rows are never joined by a tested edge. The bank has no collision. All integers representing quotient colors are three-bit vectors.

- **Seven rows, 12 edges.** Omit any one quotient color. Take the four colors in the plane opposite the omitted color as lows and the three surviving colors of its own plane as highs, with the two planes defined by the top bit. Query K_(4,3). Three distinct directions of top bit one are independent, and all four directions on a high star form an affine plane not through zero. Using each omission once gives a 56-row block with seven rows of each color and 96 edges.
- **Eight rows, 14 edges.** Low colors L=(0,1,2,4); high colors H=L+7 (XOR). Pair the high indices by (0,1) and (2,3), querying those two internal edges. A high with high partner j queries all low indices except j. Each high's four directions XOR to zero; the three cross directions are independent because their XOR is its own nonzero partner direction. The three queries incident to a low are likewise independent: the omitted high is not that low's own translate by 7, and the sum of all four high colors is 7. This block has one row of each color.
- **Eleven rows, 19 edges.** Low colors (0,1,2,3,4,5); high colors (4,2,0,7,6). In this order the high rows query the following low color sets: {0,1,2,3}, {0,1,4,5}, {2,3,4,5}, {0,2,4}, {1,3,5}. Also query the edge between the last two high rows. Directly the four directories of each high XOR to zero and span three, and all three listed directions at each low are independent (the replay checks the exact signature condition). It uses one row of every color plus an extra row at each of 0,2,4. Three seven-row blocks omitting 0,2,4 respectively complete a 32-row block with four rows of every color and 55 edges.

Since q/8 is a power of two, its residue modulo seven is 1,2 or 4. Use as many 56-row blocks as possible, then one eight-row block, two eight-row blocks, or one 32-row block respectively. Their costs are exactly ceil(12q/7); each 56-row block adds 96 with no rounding loss. The quotient labels, not the actual kernel addresses, determine every read, so the bank works in all ranks. Specific kernel lifts can be chosen in any order within each color.

## Exact replay

Verifies budgets and all one-edit signatures through 512 rows; the gadget proof covers every rank.

```js

function builder(q){
 const m=q/8,rows=Array(8).fill(0),E=[];
 const pull=p=>8*rows[p]+++p;
 function add(L,H,W,I=[]){
  const U=L.map(pull),V=H.map(pull);
  W.forEach((xs,j)=>xs.forEach(i=>E.push([U[i],V[j]])));
  I.forEach(([i,j])=>E.push([V[i],V[j]]));
 }
 const ls=[0,1,2,3],hs=[4,5,6,7],all=[0,1,2,3,4,5,6,7];
 function seven(o){
  const [L,H]=(o&4)?[ls,hs.filter(x=>x!==o)]:[hs,ls.filter(x=>x!==o)];
  add(L,H,[[0,1,2,3],[0,1,2,3],[0,1,2,3]]);
 }
 function eight(){
  const L=[0,1,2,4],H=L.map(x=>x^7), mate=[1,0,3,2];
  add(L,H,H.map((_,j)=>[0,1,2,3].filter(i=>i!==mate[j])),[[0,1],[2,3]]);
 }
 function eleven(){
  add([0,1,2,3,4,5],[4,2,0,7,6],[[0,1,2,3],[0,1,4,5],[2,3,4,5],[0,2,4],[1,3,5]],[[3,4]]);
 }
 for(let j=0;j<Math.floor(m/7);j++)for(const o of all)seven(o);
 const left=m%7;
 if(left===1||left===2)for(let j=0;j<left;j++)eight();
 else if(left===4){for(const o of [0,2,4])seven(o);eleven();}
 else throw Error("power of two only");
 if(rows.some(x=>x!==m)||E.length!==Math.ceil(12*q/7))throw Error([q,rows,E.length]);
 return E;
}
const par=x=>{let s=0;while(x){s^=1;x&=x-1}return s};
for(const q of [8,16,32,64,128,256,512]){
 const E=builder(q),sig=new Set(),adj=Array.from({length:q},()=>[]);
 E.forEach(([u,v],i)=>{adj[u].push([v,i]);adj[v].push([u,i]);});
 for(let v=0;v<q;v++)for(let f=1;f<8;f++){
  const code=adj[v].filter(([w])=>par(f&(v^w)&7)).map(([,i])=>i).join(",");
  if(!code||sig.has(code))throw Error([q,v,f,code]);sig.add(code);
 }
}

```
