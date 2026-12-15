# The Project 11 asymmetric selector can keep the actual lifted arities

Continue the [pre-mono height/coefficient split](https://github.com/eliottcassidy2000/absolute-shtuka/blob/62d89ef50ffb6eb7871e2cecb310eb4ca8e0c881/sources/heraclitus-project11-prime-selector-asymmetric-coefficient-cap-20261215.md), holding the [abc/Roth disjoint serialization](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a0a8d7a0834a76aafeb0fdc7b35134e4eb1cf787/sources/heraclitus-project11-abc-roth-exact-smallest-selector-budget-20261215.md) fixed. This changes neither its outer cap k nor its terminal charts. It removes a separate inner padding before the coefficient and height parameters diverge.

## Exact arity

Write i=card ι, l=card κ, f=card φ for coordinates, relations and multipliers, and s for stages. The actual lifted arity parameter can be

    A₀ = max(1,i+1+4sf,l+2sf,f).

Indeed [M44798:8–12](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M44798.lean#L8-L12) defines the two index types as disjoint sums of exactly these sizes. The preliminary universal property in [M09223:38–40](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M09223.lean#L38-L40) quantifies directly over all charts at a common arity bound; the minimum admissible integer for these types is A₀. When all original dimensions are bounded by k and s≤k, A₀≤k+1+4k²≤1000k^8 for k≥1. The other original premises are unchanged.

Instead of the call at the end of [M00169](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M00169.lean#L51-L61) with preliminary arity (4s+2)a, specialize the same preliminary theorem directly at A₀ and pass it into w126023. Let P(a,s,N,K) be the preliminary envelope w262951(w693083(w257939)), put K=1000k^8, and set

    q₀ = 1+P(A₀,s,N,K)
    B₀ = (10^4 k^8 q₀)^2.

The admissible interval is still max(U,B₀,q₀ C,E/k)≤J≤kS. Monotonicity at fixed A₀ is the same as in the pre-mono proof, so the least eligible outer cap k* is still the only candidate one needs to test. This is a source-level specialization of already released quantified declarations, not a Lean rebuild.

## Exact arithmetic saving on the joint layout

Here (i,l,f,s)=(8+3r,4,3r+2,4). Thus the inner arity falls from 144+54r to 41+51r. In particular the outer cap and all four stage slacks are identical; only the argument fed to the preliminary growth functions changes.

For fixed k and depth N, the explicit factor w783123 in [M09223:20–21](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M09223.lean#L20-L21) rises by a ratio

    R = (2000k^8+2)^(330 N (103+3r))

between the reduced and uniform arities. The remaining multiplier in w262951 is nondecreasing in the arity (inspect the positive powers and Nat.log/Nat.sqrt in [M67108](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M67108.lean#L6-L13)). Therefore T_old/T_new≥R for T=P, so q_old/q₀≥R/2 and B_old/B₀≥R²/4. This compares the two **sufficient budgets** only: it neither gives an upper bound for an actual common prime beyond the released selector conclusions, nor eliminates the remaining cutoff or constructs absolute shtuka.

## Arity replay

```js
for(let r=0;r<513;r++){
 const i=8+3*r,l=4,f=3*r+2,s=4;
 const coordinates=[...Array(i).keys()].map(x=>"x"+x);
 coordinates.push("unit");
 const relations=[...Array(l).keys()].map(x=>"r"+x);
 for(let j=0;j<s;j++)for(let v=0;v<f;v++){
  for(let a=0;a<4;a++)coordinates.push("lift"+[j,v,a]);
  for(let a=0;a<2;a++)relations.push("link"+[j,v,a]);
 }
 const A=Math.max(new Set(coordinates).size,new Set(relations).size,f,1);
 if(A!==41+51*r||(4*s+2)*i-A!==103+3*r)throw Error("arity mismatch")
}
console.log("513 explicit lifted-register censuses");
```
