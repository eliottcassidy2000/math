# Last-clean-split lower bound for adaptive named reads

In the [576-phase CRT clock](https://github.com/eliottcassidy2000/math/blob/3ca4d83c5814ccd9432e173924f5d29ee19ecd01/research/ramanujan_selfridge_fermat_three_star_fault_decoder_20261215.md), the four blocks are K_(9,16), with trusted XOR vertex marginals and at most one wrong answer to a distinct, single-use named edge query. The unrestricted worst-case bracket tightens from 485–502 to **487–502**. Any depth-487 strategy must have a very specific honest endgame.

## First certified honest prefix

Use zero marginals and follow the honest all-zero transcript. Let F be the graph of unread edges at a prefix. The zero board is unique among boards explaining that prefix with at most one wrong answer iff F is a forest whose components are induced in the original graph. A cycle in F costs zero false answers. A connected pair of vertices whose joining edge has already been read supplies a path plus that edge, and costs one false answer. Conversely the support of a nonzero even-degree board decomposes into cycles and would contain one of these two kinds if at most one previously read edge is nonzero.

Let T be the **first** prefix certifying zero; it exists before a correct strategy stops. Each block of its F consists of induced stars and isolates. At least two components are required per block. By counting forest edges over the 100 vertices, total components are T−476; hence T≥484.

Let e be read at T. Its two final components A and B are distinct (otherwise F is not induced). There are q≥2 allowed edges across A,B: if e were the only crossing edge, restoring e would leave an induced forest, contradicting *first* certification. Flip e's answer and no other observed answer. For each allowed crossing edge f, use the board supported on the cycle consisting of e, f, and the two unique internal forest paths (take the zero board for f=e). On that board the sole wrong answer is at f. All q distinct boards have the same prefix, including the flipped reply, so at least ceil(log₂ q) further named reads are necessary. The same construction works before T: for any component pair of F, flip the **last query between that pair**, at its own time j. The unique paths in F were unread then too. Thus every pair with q>0 imposes the deadline j≤B−ceil(log₂ q) for proposed worst-case budget B, even if the strategy changes immediately after a fault. This is an honest-path necessary condition, not a fixed-first-bank assumption.

## The two borderline cases

- T=484 leaves two components per block, necessarily an opposite pair of stars with 15 and 8 spokes. Their cut has q=121, already forcing at least seven later binary answers. The earlier star analysis gives the stronger +22 here.
- T=485 leaves three components in one block and two in the rest. A split in a two-component block has q=121. In the three-component block, every eligible split has q≥8. With one isolate, the other two stars have opposite centers and at least seven leaves each; the isolate can only make an eligible split with the star centered on its own side, of size at least eight. With no isolates, there are two centers of one side; two right-centered stars split the eight left leaves, or two left-centered stars split the fifteen right leaves. Their same-side cut sizes equal these sums. For an opposite pair the cut contains the center-center edge plus the product of the leaf counts; the only star on one side has at least seven leaves. Two or more isolates are impossible because no star then covers the remaining two bipartition sizes. Hence three more binary answers are necessary. In particular an honest prefix of 485 is incompatible even with budget 487.
- T≥486 forces at least one extra read because q≥2. Thus worst-case ≥487. Equality forces T=486, the partition profile (4,2,2,2), and a last split of exactly two crossing edges inside the four-component block. The alternative profile (3,3,2,2) cannot attain equality. The two-edge cuts are exactly two single-edge components, or an isolate and a two-spoke star centered on the isolate’s side. The disagreement after the flipped last reply is then supported on the intervening four-cycle; one named read on its unread support can separate the two hypotheses. This necessity does not construct a global 487 strategy.

The new lower bound concerns returned named answers only. It is not a lower bound for pooled XORs or a constraint on actual prime occurrence.

## Three archive transfers

- [Transport row checksum](https://github.com/eliottcassidy2000/math/blob/ae0d58b49f207751effc3997adcf3026ff04e11c/07-reflections/transport-row-checksum.md): keep the named cut between components, not the global marginal count; the cut count is exactly the branch's ambiguity.
- [Chan–Pak sixteen-core integral homotopy](https://github.com/eliottcassidy2000/math/blob/ae0d58b49f207751effc3997adcf3026ff04e11c/research/chan-pak-sixteen-core-integral-homotopy.md): an explicit cycle witness is stronger than a matching rank or the number of free addresses. No homotopy or tournament-spectrum theorem is being inferred.
- [Fano/flows status correction](https://github.com/eliottcassidy2000/math/blob/ae0d58b49f207751effc3997adcf3026ff04e11c/07-reflections/fano-primes-snarks.md): incidence constraints must be typed over the actual coefficient group. Here even-degree edge support over F₂ gives genuine cycle decomposition; no edge-coloring ↔ flow identification is needed.

The [exact/noisy-trace card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) suggested proving the certificate in the returned-answer model before reusing a pooled-code bound.

## Partition replay

The four profile counts for k=2,3,4,5 are 1,12,57,161. Least eligible cut sizes are 121,8,2,2, respectively.

```js
const star=[];
for(let l=0;l<=9;l++)for(let r=0;r<=16;r++)
 if(l+r===1||(Math.min(l,r)===1&&l*r>0))star.push([l,r]);
function count(k){
 let profiles=0,minCritical=Infinity;
 function rec(C,l,r,j){
  if(C.length===k){
   if(l||r)return;
   profiles++;
   for(let u=0;u<k;u++)for(let v=0;v<u;v++){
    let [a,b]=C[u],[c,d]=C[v],q=a*d+b*c;
    if(q>=2)minCritical=Math.min(minCritical,q);
   }
   return;
  }
  for(let i=j;i<star.length;i++){
   let [a,b]=star[i];
   if(a<=l&&b<=r)rec([...C,[a,b]],l-a,r-b,i);
  }
 }
 rec([],9,16,0);return {k,profiles,minCritical};
}
for(let k=2;k<=5;k++)console.log(count(k));
```
