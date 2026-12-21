# A full fixed-span cap-six Gilbreath crown

[Erdős's cap-five theorem](https://github.com/eliottcassidy2000/math/blob/aa4d361697b60432b7b1153ae637c1269e26fcf3/research/erdos-gilbreath-wheel105-all-span-total-unimodularity.md) proves all-span total unimodularity and finds a cap-six local crown whose columns had unequal spans. Here the crown lifts to the actual fixed-span fiber of wheel 1155. In particular the half-gap cap 5 is sharp for the all-span total-unimodularity assertion.

Take root 271 mod 1155. Use the three four-gap prefixes `3263,3245,3623` of half-span 14 and the three six-gap suffixes `453436,615436,633436` of half-span 25. All nine tapes are legal on the wheel, have the same physical cut and read index, finish at half-span 39 with state `(6,3,2,2)`, and have ten half-gaps. Target the anisotropic fourth row `111111`. The actual labeled observations across the square are

```
111111  111111  113111
111111  131111  111111
131111  111111  111111
```

Consequently the accepted matrix, after reversing the column order, is
`[[0,1,1],[1,0,1],[1,1,0]]`. Its determinant is 2 and its Smith diagonal is `1,1,2`; the minor has rank 3 over Q and rank 2 over F2. This is a minor of the full pinned incidence matrix, not a claim about the full matrix's Smith form.

## Common arithmetic admissibility

The nine corners use only these 14 half-offsets, after taking their union:
`0,3,5,9,11,14,18,20,21,23,26,30,33,39`.
Twice those offsets fails to fill any class system at the primes 2,3,5,7,11,13. Larger primes have more classes than there are sites. Thus all nine corners have a **common all-prime admissible envelope**. By CRT the base phase 271 can be extended to every finite wheel. This is not a claim of consecutive prime tapes, much less simultaneous adjacency of different branches at the same root.

## Literal replay

```js
const P=["3263","3245","3623"],S=["453436","615436","633436"];
const want=[["111111","111111","113111"],["111111","131111","111111"],["131111","111111","111111"]];
const U=new Set([0]);
for(let i=0;i<3;i++)for(let j=0;j<3;j++){
 let E=[],t=0,w="";
 for(const [k,g] of [...P[i]+S[j]].map(Number).entries()){
  t+=g;U.add(t);
  if(![3,5,7,11].every(p=>(271+2*t)%p)||g>6||k===3&&t!==14)throw Error("carrier");
  let F=[g],x=g;for(const y of E)F.push(x=Math.abs(x-y));
  if(F.length===5)w+=F.pop();E=F;
 }
 if(t!==39||E.join()!=="6,3,2,2"||w!==want[i][j])throw Error("fixed fiber");
}
for(const p of [2,3,5,7,11,13])
 if(new Set([...U].map(t=>2*t%p)).size===p)throw Error("inadmissible at "+p);
```

The search first looked for the crown in the four-emission local transfer; it then synchronized the three suffixes until they agreed in physical offset, target continuation, and full terminal state. Here the three local suffixes already have equal half-span 16 after four steps. A common continuation `36` erases the remaining state difference and emits `11` on all nine corners.
