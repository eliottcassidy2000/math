# A 1 in a ternary Gilbreath window erases all the even amplitudes

The [frozen-prime cone work](https://github.com/eliottcassidy2000/math/commit/f42476a0aa77ddf3ccb30ac4ea185005e06a4404) tests when restricted prime-derived triangles first lie in {0,1,2}. The [binary tape interface](https://github.com/eliottcassidy2000/math/commit/7c0fcb7b19d12193ebfa609d611fbfc116907003) handles {0,2}. Here is an explicit formula and optimal streaming state once the whole input window lies in {0,1,2}, even with arbitrarily many 1s.

## Exact formula in every window

Let Δ be the forward absolute difference. For a window x₀,…,x_h in {0,1,2}, put q_j=1[x_j=1]. A binomial tap j is active iff j is a binary submask of h. Then
```
Δ^h(x)_0 = 2 · XOR_active (x_j/2)   if all q_j=0;
Δ^h(x)_0 =     XOR_active q_j       if any q_j=1.
```
The second formula tests **presence anywhere in the window**, not just at active taps. In particular an inactive interior 1 can turn a would-be even-amplitude output into zero.

Proof by induction. If both parent windows have no 1, divide the update by 2 and it is XOR. If both have a 1, their outputs lie in {0,1}, so the update is XOR of their parity reads. If only one parent window has any 1, the unique 1 must occupy its exclusive endpoint, since the two parent windows overlap everywhere else. Endpoint taps are always active, hence that parent's output is 1, and its absolute difference from an even 0 or 2 is again 1. Pascal's rule gives the claimed parity at the new level. This proves that changing 0s into 2s is completely invisible *inside the union of the forward cones from the original 1s*, even when two cones have merged and their odd parities cancel.

## Exact steady-state memory at depth h

Consider a deterministic left-to-right transducer that emits the fixed depth-h value for each complete window, with no revisit to old input. After startup the exact number of distinguishable states is
```
(h+2)·2^(h−1)    for h≥1,
```
not 3^h. A state retains the parity mask of the last h inputs and the even-valued suffix strictly after its rightmost 1. If there is no 1, retain all h even values. These data update by shifting; a new 1 resets the even suffix. They suffice by the two formulas above.

For necessity, append the same h zeros to any two histories. The next h output parities recover all h prior parity bits by a triangular map with diagonal one (each crossing window starts at a new position and its first tap is active). With parity known, the windows starting strictly after the rightmost 1 recover the entire even suffix by the same triangular map after division by 2. Thus even this single continuation distinguishes every claimed state. For last 1 at position j=0,…,h−1 there are 2^j older parity choices and 2^(h−1−j) suffix choices, giving 2^(h−1) states per j. No 1 contributes 2^h more. This is a minimal finite streaming interface, not a claim of minimal universal Turing machines.

At depth eight the exact count is 1,280 states, rather than 6,561 histories. At depth nine it is 2,816 rather than 19,683. In a fixed-spine bit-matrix chart, the vanished even-amplitude entries can be changed arbitrarily inside a 1-containing window without changing this read; that freedom is physical before any unlabelled quotient.

## Replay

```js
const evolve=(x,h)=>{
 let y=x.slice();
 while(h--)y=y.slice(1).map((z,j)=>Math.abs(z-y[j]));
 return y;
};
let checked=0;
for(let h=1;h<=9;h++){
 const S=new Set();
 for(let w=0;w<3**h;w++){
  let q=w, x=[];
  for(let i=0;i<h;i++){x.push(q%3);q=Math.floor(q/3);}
  S.add(evolve([...x,...Array(h).fill(0)],h).join(""));
  for(let a=0;a<3;a++){
   const y=[...x,a], odd=y.includes(1);
   let value=0;
   for(let j=0;j<=h;j++)if((j&h)===j)
    value^=odd?+(y[j]===1):y[j]/2;
   if(evolve(y,h)[0]!==value*(odd?1:2))throw Error("window");
   checked++;
  }
 }
 if(S.size!==(h+2)*2**(h-1))throw Error("states");
}
if(checked!==88569)throw Error("count");
```

This theorem does not show that prime difference cones enter the three-symbol alphabet; it supplies an exact interface once such entry is separately certified.
