# Pure omission failures of every order on a bounded-gap integer tape

**Theorem.** For every positive k there is an increasing finite tape of odd integers, starting at 3 and having all undisturbed gaps 2 or 4, and k marked entries before a fixed terminal entry, such that every proper subset of the marks can be deleted with every normalized Gilbreath bottom still binary. Deleting all marks gives terminal height exactly 2. The normalized bottom is built from half-gaps. In particular, a bounded number of omission checks cannot certify every deletion pattern even on an integer tape with gap cap 4 before deletion.

This is a synthetic construction, not a statement that these integer tapes are consecutive primes. It extends the *mechanism*, not the prime census, in [the order-15 prime omission experiment](https://github.com/eliottcassidy2000/math/blob/5f129436159ae189a8dc2463b3cd478b73ecfc59/research/gauss-gilbreath-omission-census-order-fifteen-zero-tenth.md).

## A realizable anchor with exactly one overload

First let k>=4 be even and put L=k³+1. Prescribe the old right edge, starting at the most recent gap, to be
```
2, 0^L, (1, 0^L) repeated k−3 times,
```
then pad with zeros to length m a power of two. There are exactly k−3 ones. After this anchor, take k+1 unit half-gaps, making the k interior points optional. A deletion pattern is a composition of k+1 by the new half-gaps. Deleting all points leaves one part k+1. The initial driver 2 takes it to k−1, and the k−3 unit drivers leave height 2.

The prescribed edge has a genuine positive half-gap preimage, with all old half-gaps 1 or 2 and all old bottoms binary. To undo one append on an edge B, for i>=1 set the preceding edge entry D[i]=B[i] XOR B[i+1], since both are binary. For i=0 set D[0]=B[0]−B[1] if positive, and B[0]+B[1] otherwise. Then D[0] is 1 or 2, all later entries stay binary, and |B[i]−D[i]|=B[i+1]. The one-entry initial edge has odd value: the inverse is Pascal XOR modulo 2, and its parity is the XOR of all m original entries because m is a power of two. The k−3 ones make this parity 1, hence its actual value is 1.

## Why every proper pattern is safe

For a composition with at least two parts, each part is at most k. In the **first** new edge the running height is 1 throughout one entire block of L drivers, and it stays binary after that. Indeed if the first part is 1, driver 2 gives 1 before the first zero block. If it is 2, driver 2 gives 0 and the first unit driver gives 1. If it is 3 or larger, driver 2 gives between 1 and k−2, so one of the k−3 unit drivers reaches 1, followed by its zero block. This proves safety of its bottom.

Align later edges by letting C_r(s) be depth s+r of the r-th newly appended edge, so C_r(s)=|C_r(s−1)−C_{r−1}(s)|. All entries are at most k, since absolute difference never increases the joint maximum. On the common binary region, each preceding edge is the backward XOR difference of the next; thus, when C_1 is 1 on the long block, a binary C_j cannot have j consecutive zeros there. Otherwise its (j−1)-st backward difference would give C_1=0 at the end of that window.

Inductively suppose C_{r−1} is binary from some site in the long block through the end, as are all earlier columns on the overlapping region. Every length r−1 window within that overlap supplies a 1. In the next k(r−1) sites the new edge therefore sees at least k ones; each reduces a nonbinary state by one, with zeros leaving it unchanged. It enters the binary region by then and stays binary to its bottom. Even allowing r up to k+1, the total budget is k²(k+1)/2 ≤ k³, so every required window fits in the L-site block.

For an arbitrary order k, take any even K≥max(4,k) from this construction and bake in K−k deletions, leaving exactly k marked points. To preserve the original gap-cap assertion at the *undisturbed* tape, choose the baked-in points nonadjacent (use K=k if k≥4 is even, K=k+1 if odd and k≥3, and K=4 for k=2). For k=1, use half-gaps [1,1,2] and mark the second point from the right. This gives undisturbed bottoms 1,0,1 and merged [1,3] gives 2. This establishes the order-one case. All prescribed raw gaps on the base tape are still 2 or 4, and all proper selected patterns remain safe.

## Literal verification at even orders 4, 6 and 8

```js
function append(E,x){const R=[x];for(const y of E){x=Math.abs(x-y);R.push(x)}return R}
function construct(k){
 if(k<4||k%2)throw Error("even k>=4");
 const L=k**3+1, E=[2,...Array(L).fill(0)];
 for(let j=0;j<k-3;j++)E.push(1,...Array(L).fill(0));
 let m=1;while(m<E.length)m*=2;while(E.length<m)E.push(0);
 let B=E.slice(),rev=[];
 while(B.length){
  rev.push(B[0]);let C=[];
  for(let i=0;i<B.length-1;i++)C.push(i===0?(B[0]===B[1]?B[0]+B[1]:B[0]-B[1]):(B[i]^B[i+1]));
  B=C;
 }
 const gaps=rev.reverse();
 let R=[];for(let x of gaps){R=append(R,x);if(R.at(-1)>1)throw Error("old wall")}
 if(R.join()!==E.join())throw Error("inverse");
 return E;
}
let checked=0;
for(const k of [4,6,8]){
 const E=construct(k);
 if(append(E,k+1).at(-1)!==2)throw Error("full mask");
 function go(A,rem,first){
  if(!rem){checked++;return;}
  for(let x=1;x<=rem;x++){if(first&&x===rem)continue;const B=append(A,x);if(B.at(-1)>1)throw Error("proper mask");go(B,rem-x,false);}
 }
 go(E,k+1,true);
}
if(checked!==333)throw Error(checked);

console.log(checked);
```
