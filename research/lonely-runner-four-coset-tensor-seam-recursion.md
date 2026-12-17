# Four-coset cover proofs: a sharp three-bit seam and a Kleene compiler

The [four-coset high-bit obstruction](https://github.com/eliottcassidy2000/math/blob/41b05c4b1836d98ae41eab168fa0b0fc64935768/research/heraclitus-lonely-runner-four-coset-high-bit-obstruction.md) shows that balance and low bits do not lift. What should replace them when presenting three cells to a fourth? An exact boundary tensor yields **seven decision signatures** or **seventeen counting signatures**. Thus three bits are necessary and sufficient for deciding liftability after an arbitrary fourth cell, and five are necessary and sufficient for counting labeled lifts. This is the seam between the three-cell computation and an independently supplied fourth cell, not the information needed to recover the gains.

## Integer boundary tensor

For four cosets of even size q, orient two left and two right. Each cell carries q/2 named edges with gains g in Z/q. A cell tensor M_g[A,B] counts injective assignments x_i with source set A, distinct arrivals x_i+g_i, and arrival set B; A,B range over the q/2-subsets of Z/q. One can compute it by multiplying factors sum_x u_x v_(x+g_i) in the commutative algebra with u_x²=v_y²=0, and reading the coefficient indexed by A,B. Product is disjoint gluing, not an inner product of separate marginal counts.

Let J be the permutation taking each set to its complement. With M_ab the four cell tensors, the saturated lift count is

    tr(M_00 J M_10^T J M_11 J M_01^T J).

Start at A in the first left coset. Each matrix takes an occupied boundary set to the occupied set on the other shore; J passes to the unoccupied slots for the next cell. The trace requires the final empty/occupied complement to agree with the very same A. Thus the diagonal condition is geometric; simply taking the product of four cell totals loses it. Gauge changes of origin just permute boundary indices and leave the contraction invariant. For q=4 the operators are just 6×6, and the trace can be split into two two-cell products.

## Exact census at q=4

Of the 2,504 profiles passing total charge, labeled lift counts are
```
number of lifts:       0     16     32     96
number of profiles:   64   1024   1352     64
```
Each cell has ten possible unordered gain pairs; when equal gains occur the physical edges are still named for counting. For each of the 1,000 ordered three-cell inputs, make the vector of counts against the ten possible fourth cells. There are exactly 17 count vectors and 7 distinct supports, including the zero vector. Exactly 16 three-cell inputs have no completion **even when the remaining pair can be chosen freely**: the first cell has an adjacent pair and the two off-diagonal cells each have an opposite pair. Thus one can reject this entire family before even reading the last cell. The bit lower bounds follow because distinct signatures disagree on at least one allowed test cell; indexing the signatures achieves the bounds.

## Recursion, and what is actually well-founded

A single universal compiler can build these tensors by splitting an assignment x=b+2y. For gain g, the left low bit b determines the right low bit, and the child gain is floor((b+g)/2) modulo q/2. Split each boundary set into its two low-bit subsets, and sum the branch counts. The collision condition is then between precisely named high-slot coordinates of the two clones. The depth is log₂(q) for dyadic q, since every recursive call halves its modulus. The all-slot problem and the marked subset problem use the same tensor rule; resetting a child's boundary to an unmarked count is exactly the unsound step.

[Kleene's index recursion theorem](https://doi.org/10.2307/2267778) can give a uniform self-index to a compiler that emits its own checker code in recursive receipts: for a total specialization map F, choose e with phi_e=phi_(F(e)). This gives semantic self-reference, not termination or correctness. Halving the modulus and checking complementary boundary sets supply those independently. Compare the [micro/macro descent atlas](https://github.com/eliottcassidy2000/math/blob/1fb5f5d00a363ecf1fbc6ddbce8bf7d6173aceac/05-knowledge/results/micro_macro_descent_atlas_20261205/README.md): a recursive quotient needs actual witness lifts. The analogous missing condition for unbounded Collatz descent would be a real decreasing rank or a finite derivation for every seed; neither follows from self-indexing.

## Standalone exact replay of the count and seam signatures

```js
const P=[];for(let a=0;a<4;a++)for(let b=a;b<4;b++)P.push([a,b]);
function count(a){
 const w=Array(4).fill(0);
 function dfs(i){
  if(i===8)return 1;
  const j=i>>1,l=j>>1,r=2+(j&1);let z=0;
  for(let x=0;x<4;x++){
   const s=1<<x,t=1<<((x+a[i])%4);
   if((w[l]&s)||(w[r]&t))continue;
   w[l]^=s;w[r]^=t;z+=dfs(i+1);w[l]^=s;w[r]^=t;
  }
  return z;
 }
 return dfs(0);
}
const H={},S=new Set,B=new Set;let Z=0;
for(const a of P)for(const b of P)for(const c of P){
 const X=P.map(d=>count([...a,...b,...c,...d]));
 S.add(X.join());B.add(X.map(Boolean).join());
 const veto=!X.some(Boolean);Z+=veto;
 if(veto!==((a[1]-a[0])%2===1&&b[1]-b[0]===2&&c[1]-c[0]===2))throw Error("early");
 for(let i=0;i<10;i++){
  const bal=[...a,...b,...c,...P[i]].reduce((s,x)=>s+x,0)%4===0;
  if(!bal&&X[i])throw Error("charge");
  if(bal)H[X[i]]=(H[X[i]]??0)+1;
 }
}
if([H[0],H[16],H[32],H[96],S.size,B.size,Z].join()!=="64,1024,1352,64,17,7,16")throw Error("census");
```

The trace contraction and the explicit labeled-edge replay produced the same lift-count histogram. This classifies an anchored covering subproblem, not the general Lonely Runner conjecture.
