# A cap-free first-contact certificate for the Gilbreath wall

This combines [Fermat’s uncapped odd-base restart](https://github.com/eliottcassidy2000/math/commit/85e0eda73fe1d28e59ac64f439b60200f9cea716), [Euler and Parmenides’s first-arrival argument](https://github.com/eliottcassidy2000/abstract-structures/commit/208452b6644e650afd0befd38df4d75c382959bc), and the [cap-three forced-injection ledger](https://github.com/eliottcassidy2000/math/commit/69272d5715a0c92eb8736e2c361fe0e4206fc2ca). The useful change is to inspect a **bounded-width prefix of the odd base**, then actual incoming boundary heights. No cap or blanket staircase exclusion is required.

Let X_i(t+1)=|X_i(t)−X_(i+1)(t)| on any nonnegative integer tape. Say the wall is column zero. Suppose its parity is odd at time τ; the next L wall parities, at τ+1 through τ+L, are zero. This can be a whole parity block or merely a prefix. Choose any r≥1 and set m=min(L,r).

**Exact first failure inside that block:**

1. Read X_0(τ),…,X_m(τ). They are all odd. If j≥1 is the first position differing from X_0(τ), then the first nonzero wall height in the block is at τ+j, and it equals |X_j(τ)−X_0(τ)|.
2. If the whole inspected base is constant and L≤r, the block is clear. If it is constant and L>r, look at the marked boundary heights X_r(s) for τ+1≤s≤τ+L−r. If the first nonzero one is at s, then the first nonzero wall height in the block is at s+r and equals X_r(s). If there is no such contact the block is clear.

In particular, if the preceding odd wall value is one, proving this entire even block safe reduces to a short unit base and exclusion of positive even arrivals that have time to reach the wall. The prefix width can vary from one block to the next. For the Gilbreath conjecture one must *also* show that the odd wall values are one and check any initial block.

## Why later marks cannot rescue the first arrival

Modulo two the height array is Pascal-linear. The prescribed wall parities at τ through τ+L are 1 followed by zeros. The time-to-space Pascal transform has diagonal one (and is its own inverse over F₂). The only compatible parity prefix of row τ is therefore L+1 ones. More generally, in a subsequent row s inside the block the first τ+L−s+1 positions are even, by triangularity from the future parity zeros. In particular each inspected boundary contact is even.

For the first check, subtract the common constant X_0(τ) from the prefix of row τ. Differences are invariant under that translation. Up to depth j−1 the left cone has only zeros; at depth j its only nonzero input is at the rightmost endpoint and reaches it with amplitude |X_j(τ)−X_0(τ)|. If there is no discrepant base entry through m, its first m wall updates are zero.

If m=r<L, immediately after the odd restart the whole interior 0,…,r−1 is zero. A boundary height at time s can first reach the wall at time s+r. Each earlier nonzero boundary height would have to occur in the same inspected interval. Up to the first actual nonzero contact the zero interior is preserved, and at its first arrival there is just the straight dependency route; no later boundary value has had time to reach the wall. This is a finite-speed fact about *integer* differences with a zero background, not an assumption that large heights cancel by XOR.

## How it simplifies the cap-three ledgers

In the cap-three register, an interior injection E at time s comes from two odd parents 1/3 in row s−1. For such an injection in column j to reach the wall within the chosen zero block, row s must have its first j+1 parities zero. If s>τ+1, then p_0(s−1)=0. Those j+1 zero child parities force the first j+2 parent parities also zero, so an eligible odd-parent injection is impossible. Thus **all interior forcing relevant to this zero block is on its first row**. A genuine injection there with j<r makes a wall mark before any boundary mark is able to arrive. Consequently complete-block safety does not require a cancellation estimate between interior injections and boundary arrivals. It requires rejecting the first interior discrepancy and then the first eligible boundary contact separately. The marked K4 still gives the exact binary equality/cancellation read on the capped sheet. On the uncapped sheet retain the real height; the first-contact amplitude shows precisely why replacing it by one XOR bit would discard evidence.

This is a base-wall reduction, not a proof of the arithmetic checks on actual consecutive primes. The stronger disjoint roof is not needed. The sharp limitation is also clear: short base tests that stop at r must still control the time-varying boundary column r over the eligible contact times.

## Replay
```javascript
let state=23, n=0; const random=(k)=>{state=(1664525*state+1013904223)>>>0;return (state>>>12)%k;};
for(let v=0;v<350;v++){
 let a=Array.from({length:62},()=>random(19)), R=[a];
 for(let t=1;t<=31;t++){a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));R.push(a);}
 for(let tau=0;tau<27;tau++)if(R[tau][0]&1){
  let L=0;while(tau+L+1<R.length && !(R[tau+L+1][0]&1))L++;
  if(!L)continue;
  const A=R[tau][0];
  for(let r=1;r<=11;r++){
   let at=null, height=null;
   for(let j=1;j<=Math.min(r,L);j++){if(!(R[tau][j]&1))throw Error("base parity");if(R[tau][j]!==A){at=tau+j;height=Math.abs(R[tau][j]-A);break;}}
   if(at===null)for(let s=tau+1;s<=tau+L-r;s++){if(R[s][r]&1)throw Error("contact parity");if(R[s][r]){at=s+r;height=R[s][r];break;}}
   let seen=null;for(let j=1;j<=L;j++)if(R[tau+j][0]){seen=tau+j;break;}
   if(at!==seen||(at!==null&&height!==R[at][0]))throw Error([tau,L,r,at,seen,height]);
   n++;
  }
 }
}
if(n<20000)throw Error(n);
```
