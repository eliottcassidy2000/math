# An anchored first hit that later rejoins an entire nonterminal row

The [single-endpoint lift](https://github.com/eliottcassidy2000/math/blob/d9ab1a8282760ef98cebf42742ae03ef52e50d26/research/gilbreath-first-hit-endpoint-lift-sharp-dyadic-precision.md) gives a hidden wall failure at depth four in a prime-valued tape beginning at 2. The [consecutive-prime interior/gluing examples](https://github.com/eliottcassidy2000/math/blob/4b3d6e3df6782221339089a872abd2cc8453dd5b/research/gilbreath-dyadic-first-hit-and-rejoin-consecutive-prime-witnesses.md) are a distinct scope. Here the first hit is anchored at 2 and invisible from an *exact full later row of length two*, and therefore from its right entry and every deeper row as well.

For Q≥11 put U=Q−9 and take the seven-site tape T_Q=(2,3,5,7,Q,Q+2,Q+6). Direct folding gives
```
depth 1:  1, 2, 2, Q−7, 2, 4
depth 2:  1, 0, U, U, 2
depth 3:  1, U, 0, U−2
depth 4:  U−1, U, U−2
depth 5:  1, 2
depth 6:  1
```
At Q=11 this is the genuine seven-prime prefix. At every Q>11 the wall first fails at depth four. Both tapes agree exactly on the entire depth-five row (1,2), not just on its left height, and agree entrywise through all rows modulo every divisor of Q−11. The complete comparison record of the *first-hit cone*, on the first five source sites, is unchanged. The larger seven-site cone has two changed ties, so do not claim an unchanged global sign record.

For a literal prime-valued example take Q=107, with the tail (107,109,113). Mod 32 records agree and the hidden height is 97. Starting with Q=11 and requiring Q>11, the least Q in this three-prime-tail family at precision k=1,…,14 is
```
17, 107, 107, 107, 107, 12107, 20747, 20747, 124427, 1207307, 1628171, 6967307, 23592971, 23592971.
```
These are exact bounded primality checks, not a general prime-triplet theorem. At arbitrary k the fixed progression Q≡11 mod 2^k has no finite wheel obstruction for the triple: at odd p the three offsets never fill all classes (at p=3 they occupy only two), and p=2 is already fixed. Prime tuples at all precisions would follow from Dickson, not Dirichlet alone. All nontrivial examples here skip primes between 7 and Q. No counterexample to the genuine prime-2 wall is asserted.

## What can safely be glued?

Let L_i be the wall and c_i the lateral right parent producing the next L, so L_(i+1)=|c_i−L_i|. For a tape with odd wall and even lateral parents, if an interval enters with L=1, its first failure is exactly the first indexed parent c_i≥4: at every earlier gate c_i is 0 or 2 and preserves 1. The lateral parents come from the triangle strictly to the right of the wall, so changing the wall does not change them. For adjacent certified intervals retain the earliest marked ≥4 driver, in a common source address convention (or record no such driver). Gluing takes the earlier address after shifting the right interval by the length of the left. This statement applies to first failure from entry height 1, not to return times after failure. Exact agreement on the meeting row proves all *future* equality, but cannot replace the already-recorded first address.

```js
function prime(n){if(n<2)return false;if(n%2===0)return n===2;for(let a=3;a*a<=n;a+=2)if(n%a===0)return false;return true;}
function tri(q){let a=[2,3,5,7,q,q+2,q+6],R=[a];while(a.length>1){a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));R.push(a);}return R;}
const T=tri(11), q0=[17,107,107,107,107,12107,20747,20747,124427,1207307,1628171,6967307,23592971,23592971];
for(let k=1;k<=14;k++){
 const M=2**k;let q=11+M;while(q<=q0[k-1]&&![q,q+2,q+6].every(prime))q+=M;
 if(q!==q0[k-1])throw Error("least triplet in family");
 const R=tri(q);if(R.some((r,i)=>r.some((x,j)=>(x-T[i][j])%M))||R[4][0]!==q-10||R[5].join()!=="1,2"||R[6][0]!==1)throw Error("row rejoin");
}
```
