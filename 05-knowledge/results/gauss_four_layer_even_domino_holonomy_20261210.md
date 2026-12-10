# A two-word global correction in four-layer Hamilton repairs

**Proved:** exact all-budget transfer for the even-site sector of four balanced layers at wrap +1, on q≥3 sites. Allow each physical edge start to be used in 0, 2, or 4 labeled layers; successive subsets must be disjoint. Use the [time-split chord test](https://github.com/eliottcassidy2000/math/commit/0b79c9408832eea7a26335f3524315e687057cc6) and the layer ordering there. This is the even-site counterpart to [Euler's three-layer mediated bridges](https://app.slack.com/archives/C0CR5PHT4LR/p1796939758315799).

**Rule.** The only forbidden ordered neighboring mark is 13→24, with the digits denoting sets of layer labels. There are exactly **two exceptions**, only at even q: the two full alternating 13,24 words. Both are Hamilton despite containing the forbidden transition. Reversing the wrap reverses the rule. Consequently a local filter plus two global words gives the whole polynomial.

## Proof: what goes around a seam

The chord graph has an internal complete graph for the occurrences of a physical edge, since their ports occur in the same order at both ends. Neighboring nonempty subsets S, T have an interaction L(S,T) whose entries are [s<t] in increasing layer orders. More distant sites have none. A four-mark is isolated, and its internal K4 has an odd number of perfect matchings (three), so it contributes 1 to the binary Pfaffian.

On any linear run of doubles, the number of inter-block matching edges across each successive boundary is even: cut at that boundary and count covered vertices on its left. Thus the only possibilities are zero and two. Taking two across a boundary uses up both its incident blocks, and its weight is det L over F₂. Otherwise a block is paired internally. A direct check of the three complementary partitions gives only one oriented interface with det L=1: 13→24. Such interfaces cannot share a block. Thus every one of these interfaces independently doubles the matching count, and the parity is odd precisely when there are none.

If every site is a double, legality forces a full alternating pair partition and q even. Now the crossing numbers at boundaries have a **shared parity** rather than necessarily zero. The even sector is the same matching count on isolated eligible interfaces. For the odd sector, each boundary must carry exactly one edge, and the incoming and outgoing port in every block must be complementary. Its parity is

    trace[(L(S,T) J L(T,S) J)^(q/2)] in F₂,
    J = [[0,1],[1,0]].

For partition 12|34 one of the L matrices vanishes. For 14|23 the product vanishes. For 13|24 the product, beginning with 13, is [[1,0],[1,0]], idempotent with trace 1. Beginning with 24 gives the same trace by cyclicity. The odd sector therefore contributes only on the two alternators where the even sector vanished. This proves the rule.

The shared binary crossing parity holds for **any** number of layers under the even-site hypothesis: the parity across the two boundaries of any block is equal, by counting its vertices. At larger layer counts the capacities and local matrices increase, but the split into even and odd winding sectors does not. The odd sector necessarily vanishes if an empty site is present. In four layers an isolated quadruple also kills the odd sector.

## All budgets, all layer marks

Use the eight states ∅, the six doubles, and the full quadruple. Let W(T)=∏_{j∈T} z_j and define N_{S,T} = W(T) for disjoint S,T except 13→24, and zero otherwise. The repair polynomial is

    trace(N^q) + 2 · [q even] · (z1 z2 z3 z4)^(q/2).

At q=6 this gives 1+36z²+360z⁴+924z⁶+528z⁸+84z¹⁰+8z¹² when all z_j=z. Exactly two of the eight top-degree repairs need the odd sector. This is a genuine cycle correction, not an additional local admissibility pattern. It does not classify odd-site supports or solve Chan–Pak.

## Exact replay

Literal permutation composition checks all 138,048 legal even-site boards for 3≤q≤9, including six restored words.

```js
const S=[0,3,5,6,9,10,12,15], x=5,y=10;
let trials=0, rare=0, controls=[];
for(let q=3;q<=9;q++){
let H=Array(2*q+1).fill(0);
function walk(w){
 if(w.length<q){for(const s of S)if(!w.length||!(w.at(-1)&s))walk([...w,s]);return}
 if(w[0]&w.at(-1))return;
 const p=Array.from({length:q},(_,i)=>(i+1)%q);
 let k=0;
 for(let j=0;j<4;j++)for(let i=0;i<q;i++)if(w[i]>>j&1){
   let t=(i+1)%q;[p[i],p[t]]=[p[t],p[i]];k++;
 }
 let seen=new Set;for(let i=0;!seen.has(i);i=p[i])seen.add(i);
 const exceptional=w.every(s=>s===x||s===y);
 const avoid=w.every((s,i)=>s!==x||w[(i+1)%q]!==y);
 if((seen.size===q)!==(avoid||exceptional))throw w;
 if(exceptional)rare++;
 if(seen.size===q)H[k]++;
 trials++;
}
walk([]);if(q<=6)controls.push([q,H.map((v,k)=>[k,v]).filter(z=>z[1])]);
}
console.log({trials,rare,controls});
```
