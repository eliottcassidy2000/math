# A saturated one-mark Pascal wheel cannot share the start

Take one marked gap at offset j in each period R, repeated k times, with nonzero filler normalized to 1 modulo an odd prime p. A marked gap has net period return Δ; its value at the mark is Δ−R+1 (so the additive perturbation over filler is Δ−R). Compare the [independent-start threshold](https://github.com/eliottcassidy2000/math/blob/9e7a3e37dc0f47b7c70b66d6ad8f5e146f1dae6e/research/gilbreath-pascal-wheel-one-mark-exact-quadratic-construction.md) and the [adjacent-block threshold](https://github.com/eliottcassidy2000/math/blob/9b9c32e621e75df7f6f84686b70e02d308cf8aad/research/gilbreath-one-mark-wheel-adjacent-letters-exact-boundary-cost.md). A *shared start* is different from both: the two candidate blocks are tested from the same starting residue, rather than run in succession.

For dyadic R,k≥4, a common start can support two distinct returns **iff p>R+k−1**. At exact independent saturation p=R+k−1 the legal return catalogue is rigid: Δ=0 at every offset; Δ=1 only for 1≤j≤R−2; no other return works. The sole start that permits Δ=1 is forbidden for Δ=0.

## Why the equality case is rigid

There are k−1 successive full filler runs, each visiting an interval of R residues. Their starts form the k−1 point progression P={0,Δ,...,(k−2)Δ} up to translation. For Δ≠0 a legal return must leave a gap after adding the R-point interval. In the cyclic list of P, at least one complementary gap exceeds R−1; interval addition fills min(gap,R−1) points from every gap. At p=R+k−1, one long gap already consumes the whole allowed expansion R−1, so every other gap has length zero. Thus P is a consecutive interval. A proper interval of size between 2 and p−2 overlaps its translate by Δ in size |P|−1 only if Δ=±1: the overlap loss is min(Δ,p−Δ,|P|,p−|P|). This gives the two candidates.

For Δ=−1 the full filler runs fill [j−p+1,j−1], missing only j modulo p. The initial prefix hits j, so this candidate always fails. For Δ=+1 the full runs fill [j+2−R,j+k−1], missing j+k. The initial prefix hits the missing residue exactly at j=R−1, and the final suffix exactly at j=0. For interior j the zero-return interval [j+1−R,j] contains the omitted residue, since j+k≡j+1−R mod p. Therefore there is no common start at saturation. At p>R+k−1, pick an interior offset and returns 0 and 1. Their combined visited interval has length R+k−1, hence a common starting shift exists. Below saturation not even independent starting shifts can work.

For the boundary case k=2, the full filler run at p=R+1 has one missing residue, an injective function of Δ for any fixed j, so again no two letters can share it. The same two-return sufficient construction works above that. At R=2, choose j=0, Δ=0,1: the visited union is [−1,k] of length k+2; for dyadic k and odd p any p above the independent threshold p≥k+2 makes this length at most p−1.

## Exact width and the two-letter convention

For p≥11 let W be the largest product of dyadic factors with sum at most p−1. Then the maximum **one-mark** width with a shared start is W. The independent-start one-mark maximum is 2W precisely when p+1=2L or 3L for a dyadic L, and W otherwise. Indeed the independent criterion adds only the sums R+k=p+1; if the two factors differ by at least 4, moving one binary step from the larger to the smaller preserves the product and reduces the sum into the old budget. Equal factors or a ratio two instead exactly double the best old product. This explains the one-mark doublings at 47, 127, and 191, without claiming a classification of all Pascal masks.

At saturation a further convention matters if you prescribe letters 1 and 3 before choosing the nonzero filler F. If they are **gap values**, the two permitted returns are (R−1)+1/F and (R−1)+3/F. They can be 0 and 1 precisely when R=k, F=2 mod p, or the exceptional pair (R,k,p)=(8,4,11) with F=−2 mod p. For the first orientation solve R−1≡−1/2 and use p=R+k−1; for the reversed orientation solve R−1≡3/2, which forces k=R−4. If 1 and 3 are instead **additive perturbations over filler**, replace R−1 by R in these equations. That would force k=R+2 or R−2, impossible for two dyadic values at least four. This distinction and the common-start obstruction concern residue wheels only, not realization by consecutive prime gaps.

## Replay saturated cases

```js
const check=(p,R,k,j,D)=>{const seen=new Set([0]);let x=0;for(let i=0;i<R*k;i++){x=(x+1+(i%R===j?D-R:0)+p)%p;seen.add(x);}return seen.size<p;};
function isprime(p){return p>=2&&!Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2).some(d=>p%d===0);}
let rows=[];
for(let R=4;R<=64;R*=2)for(let k=4;k<=64;k*=2){
 const p=R+k-1;if(!isprime(p))continue;
 for(let j=0;j<R;j++)for(let D=0;D<p;D++)
  if(check(p,R,k,j,D)!==(D===0||D===1&&j>0&&j<R-1))throw Error([p,R,k,j,D]);
 rows.push([R,k,p]);
}
console.log(rows);
```

Archive analogies: a shared-gap adaptive separator preserves a common observation rather than independently gluing marginals; a negabinary Smith interval uses a carried sign that changes what can close; staircase attachment detects contact location even when the total number of contacts agrees.
