# What the tangent topology walks forget: quartets and an exact collision at 27

The [saturated-history count](https://github.com/eliottcassidy2000/abstract-structures/blob/13f21c26a8ae56b293339737fc0f5a8200e32c44/tournament-topology/saturated-refinement-history-generating-functions.md) identifies shortest saturated walks on 3k spine vertices with chronological full binary trees on k triple births. At a binary merger of i and j triple blocks, one of the 9ij crossing arcs must be kept (it is on the marked spine), so a *particular topology history* with underlying tree T has
```
W(T) = product over internal nodes v of (9 i_v j_v - 1).
```
Chronological order does not affect this product. Below, unordered shapes identify left-right swaps even independently at different nodes. This only makes the collision test stricter; the actual histories live on an ordered spine.

## 1. The first shape-sensitive digit is a quartet count

Set x_v=i_v j_v. Every pair of leaves contributes to x_v at precisely its least common ancestor, so S=sum x_v=binom(k,2). This gives
```
W(T) = (-1)^(k-1) (1 - 9 S) mod 81
```
for **every** shortest saturated topology history, before summing the tangent numbers.

Let Q(T) count unordered four-leaf sets whose least common ancestor splits them 2+2. Squaring x_v counts an ordered pair of crossing leaf-pairs. Equal pairs contribute x_v, pairs sharing one leaf contribute 2[binom(i_v,2) j_v + i_v binom(j_v,2)], and four distinct leaves contribute 4 binom(i_v,2) binom(j_v,2). Every triple splits 1+2 at exactly its least common ancestor. Therefore
```
sum x_v^2 = binom(k,2) + 2 binom(k,3) + 4 Q(T).
E2 = sum_{v<w} x_v x_w = [ S^2 - S - 2 binom(k,3) ] / 2 - 2 Q(T).
W(T) = (-1)^(k-1) (1 - 9 S + 81 E2) mod 729.
```
Hence at fixed k the lift count modulo 729 and Q(T) modulo 9 determine one another (81 times 2 is 81 times a unit modulo 9). The comb and balanced four-leaf shapes have Q=0 and Q=1, and their weights 3536 and 2240 differ modulo 729, but agree modulo 81. Independently, every history weight is divisible by 2^floor(k/2): any merger of two odd leaf counts contributes an even factor, and exactly floor(k/2) such mergers remove the excess odd counts between the k singleton leaves and the root.

## 2. Even the entire merger product profile is not faithful

Write C for the four-leaf comb, B for the four-leaf balanced tree, and e for a leaf. The unordered trees
```
(C,(e,B)) and (B,(e,C))
```
have nine leaves each and are nonisomorphic: their root subtrees of four leaves have distinct types. But both have the same multiset of x_v, namely [1,1,1,2,3,4,4,20]. The root contributes 4*5, joining the fifth leaf contributes 4, and the internal signature is the union of the same two four-leaf subtrees. Therefore the collision is stronger than equality of W: every polynomial product of a common function of x_v agrees. A fixed chronology is not needed; both shapes have legal shortest saturated realizations on 27 vertices.

The same exchange makes nonisomorphic nine-leaf profiles without requiring labels, and extends to 2s+1 leaves using any two distinct s-leaf shapes in place of C,B. Nine is the first collision both for the multiset and for the integer W itself. The exhaustive enumeration below gives 46 unordered shapes and 45 distinct values of each observable at nine leaves. Both are injective through eight leaves:
```js
const L=[[],[{s:"*",w:[]}]];
for(let k=2;k<=9;k++){
  const seen=new Map(), products=new Set(), out=[];
  let hit=false;
  for(let i=1;i<=k-i;i++){
    const j=k-i;
    for(let a=0;a<L[i].length;a++) for(let b=i===j?a:0;b<L[j].length;b++){
      const u=L[i][a],v=L[j][b];
      const w=[...u.w,...v.w,i*j].sort((a,b)=>a-b);
      const s="("+u.s+v.s+")";
      const key=w.join(",");
      if(seen.has(key)) hit=true;
      seen.set(key,s); out.push({s,w});
      products.add(w.reduce((a,x)=>a*BigInt(9*x-1),1n));
    }
  }
  if(out.length!==seen.size+(k===9?1:0) ||
     out.length!==products.size+(k===9?1:0) || hit!==(k===9))
    throw Error("wrong first collision at "+k);
  L.push(out);
}
```
This is an information-loss statement about a marked tree lift, not an implication for Paley(27), Collatz, or an absolute shtuka.
