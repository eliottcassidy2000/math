# Joint high/low covers for the three Pascal views

[Euler's shared ordinary toll budget](https://github.com/eliottcassidy2000/math/blob/7b3e7157ffdf1088b818a2dfc3f1e16074795760/research/gilbreath-prime2-three-view-shared-toll-budget.md) and [Hardy's nondyadic low-address mergers](https://github.com/eliottcassidy2000/math/blob/472554d5025cedc9c1bfbbdf19a8ad1181f4e74c/research/hardy-gilbreath-three-view-nondyadic-low-address-mergers.md) retain opposite sides of the same rank-one atoms. One can use both simultaneously without deducting the same rank twice.

For one view write the exact post-crop matrix as M=Σ_i h_i l_i^T, with each outer product carrying its original endpoint/phase ID. For any subset I of these atoms,
`rank M ≤ rank{h_i : i∈I} + rank{l_i : i∉I}`.
Group some atoms by shared high row *and the rest* by shared low column. The inequality follows by splitting the matrix, and works over F₂ with no assumption of genericity. Minimize separately in each of the three views, then add. This total can be combined by taking the minimum with the separately proved Euler/Hardy numerical budgets, not by subtracting their savings a second time.

**What is the sharp support-only bound?** The minimum over I is exactly the largest number of atoms simultaneously independent on both sides, by [Edmonds's matroid intersection theorem](https://www.sciencedirect.com/science/article/pii/S0167506008708173). It is also the exact generic rank of Σ_i t_i h_i l_i^T for independent scalars t_i: Cauchy–Binet expands any minor into square-free, individually named products of the t_i. A jointly independent set supplies a nonzero coefficient in a minor, and no distinct set gives that same monomial. Shared physical coefficients or the specialization t_i=1 can lower this generic rank by cancellation, so it is only a ceiling for the actual collar. In particular a proposed failure can be rejected whenever the sum of the three optimized ceilings is below the certified lower rank. The high oracle can use the bounded frontier calculation when the allowed origins are in a short offset band; the low oracle keeps the *actual* cropped low masks, not just their support sizes.

**Six Pascal endpoints show the strict gain.** Set P=8, K=0, c=0 and use D=8,9,10,27,43,59. Equivalently D=16d+8+r with (d,r)=(0,0),(0,1),(0,2),(1,3),(2,3),(3,3). The even bank vanishes; the mixed and odd banks are identical. In both nonzero banks each atom is e_d e_r^T, since the lone nonzero binomial coefficient of c=0 is at zero. The high-only and low-only ranks are each four per bank, so either separate ceiling gives total eight. The first three atoms share one high row and the last three share one low column, giving total four, attained by the actual summed matrices. Translating each D by 2PK puts the identical fixture after the specified high projection. These are exact endpoint matrices, not a feasible actual-prime route or improvement to the current numerical first-failure bound by themselves.

**Replay.**
```js
const assert=require('node:assert/strict');
function rank(V){let B=[];for(let x of V)for(let i=31;i>=0;i--)if(x>>>i&1){if(B[i])x^=B[i];else{B[i]=x;break;}}return B.filter(Boolean).length;}
const D=[8,9,10,27,43,59], P=8;
const H=D.map(d=>1<<(d>>4)), L=D.map(d=>1<<(d&7));
const rows=Array.from({length:4},(_,t)=>D.reduce((z,d)=>z^((d>>4)===t?1<<(d&7):0),0));
assert.deepEqual([rank(H),rank(L),rank(rows)],[4,4,2]);
let cover=Infinity,common=0;
for(let m=0;m<1<<D.length;m++){
 const a=H.filter((_,i)=>m>>>i&1),b=L.filter((_,i)=>!(m>>>i&1));
 cover=Math.min(cover,rank(a)+rank(b));
 const l=L.filter((_,i)=>m>>>i&1);
 if(rank(a)===a.length&&rank(l)===l.length)common=Math.max(common,a.length);
}
assert.equal(cover,2);assert.equal(common,2);
assert.equal(2*rank(rows),4);
```
