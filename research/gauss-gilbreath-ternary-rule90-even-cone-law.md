# Exact ternary Gilbreath lift: an odd entry blocks the whole high-bit cone

After the [cap-nine reduction at depth 32](https://github.com/eliottcassidy2000/math/blob/ed62dc81bbea37bd6f429ff81cbd4f9af301ac71/research/gauss-gilbreath-cap-nine-maximal-heights-4-and-32.md), divide by four to obtain an input row x in {0,1,2}. This note gives the exact integer evolution on any such row, above the [ordinary Rule 90 parity shadow](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule90-three-integral-ledgers.md).

Write P_i=[x_i=1] and H_i=[x_i=2]. Let D denote the forward XOR difference on binary rows. At every depth t, the parity row is D^t P, and the high bit is
```
H_i(t) = [P_i=P_(i+1)=...=P_(i+t)=0] · (D^t H)_i.
```
Thus **one odd entry anywhere in the initial light cone kills the high bit**, even when the XOR parity of that cone vanishes. On a wholly even cone the integer evolution is exactly twice the Pascal stencil. This makes the separating marker a zero-run boundary, not merely the coefficient mask of the parity stencil. It applies to any ternary input and does not assume prime adjacency.

## Proof

The one-step high output is 1 exactly for parent pair 0/2 or 2/0. If the high output at depth t is 1, one parent at t−1 is high, and the other has even parity. By induction the first parent's entire input cone has parity zero. The other parent's parity is a Pascal linear form on the shifted overlapping cone, and the only new input bit occurs at its outer endpoint, whose Pascal coefficient is 1. Its even parity therefore forces that one remaining input bit to vanish. This proves necessity. Conversely, if every initial bit in the cone is zero, the entire cone evolves in {0,2}, so the high bit is precisely the Pascal XOR. Finally, parity itself is always given by XOR, because |a−b|=a+b mod 2.

## Exact erasure depth for a given parity mask

Let r be the longest all-zero run of P. For any assignment of initial high bits compatible with P, the high layer vanishes by depth r. This uniform bound is sharp: when r>0, put one high bit at the endpoint of a run of length r, and set all other high bits to zero. Its cone has high value at depth r−1 by the endpoint coefficient. For a cyclic initial row of odd period n and nonzero even-weight P, r<=n−2, with equality for two adjacent odd entries; this proves the observed extinction depths on small odd cycles. For a wholly even periodic row, this argument imposes no extinction time: the upper layer runs its own exact Rule 90.

In cap nine the criterion is applied after depth 32, not directly to the original gaps. It settles what extra information is sufficient for the exact tail, but does not supply a uniform short bound on the even runs in that actual depth-32 row or prove the prime-2 wall.

## Replay
```js
for(let n=1;n<=9;n++)for(let j=0;j<3**n;j++){
 let x=j.toString(3).padStart(n,"0").split("").map(Number);
 const p=x.map(z=>z%2);let h=x.map(z=>+(z===2)),y=x;
 for(let t=0;t<n;t++){
  for(let i=0;i<y.length;i++)if(+(y[i]===2)!==Number(!p.slice(i,i+t+1).some(Boolean))*h[i])throw Error([n,j,t,i]);
  h=h.slice(1).map((v,i)=>v^h[i]);y=y.slice(1).map((v,i)=>Math.abs(v-y[i]));
 }
}
```
