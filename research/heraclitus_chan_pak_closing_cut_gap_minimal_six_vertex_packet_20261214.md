# Closing-path cuts do not force Hamilton packets: a six-vertex minimal obstruction

[The Chan–Pak endpoint cut](https://github.com/eliottcassidy2000/abstract-structures/blob/6a29374a27a43cfac5999dd28d0ffb084cce2ebf/cards/marked-ray-escape/chanpak-endpoint-cycle-budget-subsets.md) is a necessary test on the closing-path matrix: rotating each directed Hamilton cycle contributes one copy of its directed permutation matrix. In particular every row and column sums to the number of cycles C, and every nontrivial cut must carry at least C in each direction. These tests are exact at C=1 for decomposing a putative closing matrix into Hamilton permutations. **At C=2 they already fail on six vertices, which is the least possible order.** The same support gives a counterexample at every C≥2.

Use vertices 0 through 5 and two permutations
```
P = (0 1 3)(2 4 5),     Q = (0 4 1 5 2 3).
```
The union of their directed arcs has no loops or opposite pair, so it extends to a marked tournament. In fact, its only directed Hamilton cycle is Q. To see this, any permutation supported on the union is a perfect matching in its bipartite row/column graph. The coordinates where P=Q are 3 and 5. On the other row coordinates, the permutation P^-1 Q has the single cycle (0 2 1 4). Choosing a Q edge at one of these rows forces the Q edge at the next row (otherwise both choose the same target), hence all four. If no Q edge is taken then all four use P. Thus the only permitted permutations are P and Q, and P is disconnected as a cycle cover.

Given C≥2, put a=floor(C/2), b=ceil(C/2). Form the integer arc matrix B=a P+b Q (P,Q here denote permutation matrices). All row and column sums equal C. On any nontrivial vertex subset S, Q crosses outward at least once. If P also crosses outward at least once then the total is at least a+b=C. The only nontrivial subsets not crossed by P are its two triangles. Q crosses outward **twice** from each, so those cuts carry 2b≥C. Incoming cut counts agree by balance. The test therefore passes for every subset.

But choosing a Hamilton permutation from this multiset consumes a copy of Q; at most b such copies are possible because its four nonshared arcs appear with multiplicity b. In particular the remaining a portions cannot be filled with Hamilton permutations. The support and claim are independent of how the unspecified tournament arcs are oriented: absent edges cannot participate in a proposed decomposition of B.

Minimal order: any integral nonnegative matrix with all row and column sums C decomposes into C permutation matrices by Hall's condition on its positive support (count C units per vertex on both sides) and repeated subtraction. If the support has no loops or opposite arc pairs, every cycle in each permutation has length at least three. On fewer than six vertices, two such cycles cannot coexist. Thus any decomposition there already consists of Hamilton permutations, irrespective of the cut test. At C=2 and six vertices the example is a tight initial failure. It does not identify the actual cycle set of an arbitrary tournament or constrain the unmarked scalar Hamilton-path spectrum.

## Matrix translation

This is the failure of passing from balanced integer marginals and all individual cycle cuts to a **simultaneous integer packet decomposition**. The obstruction is not rank or a missing marginal: one nontrivial alternating cycle in the row-to-column matching register leaves only two perfect matchings; exactly one is physically connected. This is different from the [open-endpoint rectangle gate](https://github.com/eliottcassidy2000/math/blob/1bd2b1a241e0965648fdff9cdfa83262cdef5bac/research/heraclitus_chan_pak_marked_endpoint_insertion_and_rectangle_defect_20261214.md), which preserves the closing matrix and breaks an inequality among forward endpoint entries.

```js
const P=[1,3,4,0,5,2],Q=[4,5,3,0,1,2],n=P.length;
const choices=P.map((p,i)=>new Set([p,Q[i]]));
if(choices.some((N,i)=>[...N].some(j=>i===j||choices[j].has(i))))
 throw Error('support not orientable');
const valid=[];
function go(i,used,R){if(i===n){valid.push(R);return;}
 for(const j of choices[i])if(!(used>>j&1))go(i+1,used|(1<<j),R.concat(j));}
go(0,0,[]);
if(valid.length!==2||!valid.some(R=>R.join()===P.join())||!valid.some(R=>R.join()===Q.join()))
 throw Error('matching count');
for(let C=2;C<=80;C++)for(let S=1;S<(1<<n)-1;S++){
 let out=0;
 for(let i=0;i<n;i++)if(S>>i&1){
  if(!(S>>P[i]&1))out+=Math.floor(C/2);
  if(!(S>>Q[i]&1))out+=Math.ceil(C/2);
 }
 if(out<C)throw Error('cut');
}
```
