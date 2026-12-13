# Fixed-wall prime heights are far below the all-addition ceiling

The [near-ceiling rail counter](https://github.com/eliottcassidy2000/math/commit/83ce26b5ce9c5e9bccd2b419763b0f05eafb055c) and [wheel compiler](https://github.com/eliottcassidy2000/math/commit/51bc2fc2c8ac0efd217db92de83b11223b2f650c) are exact within a small-deficit interface. Here's a scale test for placing that interface on the real prime array, including [Euler's two-predecessor variant](https://github.com/eliottcassidy2000/abstract-structures/commit/d071a55b63783a951dc60a3e5ee0b58f4a50ceae). Use the [actual protected Pascal parity](https://github.com/eliottcassidy2000/math/commit/4405e388f228938b04bca7a6baa590ab06d9fe9b), not an assumption that prime gaps are random.

Let p_0=2,p_1=3,... and x_j=(p_(j+2)−p_(j+1))/2. Write X_i(t) for the absolute-difference array starting at x. Fix any starting column c and time t. On the proposed wall of that cone put b_s=X_c(t+s) mod 2. Its all-addition ceiling is B_n=sum C(n,s)b_s. This is also a lower bound for the ceiling of the *actual* wall word, whether or not Gilbreath holds.

**The half-deficit at the actual endpoint, and the sum of the half-deficits at its two predecessors, both grow faster than every fixed power of n.** Indeed the protected fixed-column parity result gives infinitely many ones in b. For any fixed exponent A, choose one such index s>A+1. Then B_n>=C(n,s), which grows as n^s/s!. On the other hand both actual predecessors and the endpoint are O(n log n): each is a difference apex of fixed time t or t+1 on gaps with indices at most c+n+t+1; iterated absolute differences never exceed the maximum input on their support, and p_j=O(j log j) by the prime number theorem. Finally the *sum* of the two predecessor ceilings is exactly B_n by Pascal, even when their actual difference is small. Thus merely isolating a large final subtraction cannot restore a polynomial deficit on any fixed anchor. All statements remain true for actual ceilings with the full nonnegative wall entries.

## A reusable necessary test for moving anchors

For *any* wall of length n+1, if two actual predecessor heights sum to at most H and their total half-deficit is at most D, every nonzero wall entry at offset s requires C(n,s)<=H+2D. This follows by retaining only that entry in the nonnegative all-addition sum. In particular, if H+2D<=C*n^A, choose a fixed integer m>A. For sufficiently large n, every wall entry with offset in [m,n−m] must vanish. The analogous single-endpoint version holds with H as the endpoint bound. This makes the placement problem explicit: to reuse a polynomial deficit budget on long windows, seek a *central zero parity run* before running the integer rail counter. A lone parity-one cell out of the guard disproves the applicability of the proposed budget, not the validity of Gilbreath. Central evenness is only necessary; full integer heights still need checking.

## Small exact illustration

At width 64 from the usual prime half-gap origin, the parity-only all-addition ceiling is 7,002,446,497,614,792,533. The actual endpoint has height 7 and its two predecessors sum to 7. Therefore even using only parity wall data, either budget would already need to be at least 3,501,223,248,807,396,263. Direct replay:

```js
let ps=[];
for(let k=2;ps.length<210;k++)if(ps.every(d=>d*d>k||k%d))ps.push(k);
const x=ps.slice(2).map((p,i)=>(p-ps[i+1])/2);
let y=x.slice();const w=[];
for(let t=0;t<=128;t++){w.push(y[0]&1);y=y.slice(1).map((v,i)=>Math.abs(v-y[i]));}
function choose(n,k){let b=1n;for(let i=1;i<=k;i++)b=b*BigInt(n-i+1)/BigInt(i);return b}
for(const n of [16,32,64,128]){
 const B=w.slice(0,n+1).reduce((s,b,i)=>s+BigInt(b)*choose(n,i),0n);
 const pred=x[n-1]+Math.abs(x[n-1]-x[n]);
 console.log(n,B.toString(),x[n],pred);
}
```

No prime-side upper bound on a suitably moving anchor, and no proof of Gilbreath, is asserted.
