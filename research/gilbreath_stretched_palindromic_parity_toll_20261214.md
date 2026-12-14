# A dyadically stretched ramp hides the last toll on both ribs

The [extra prime toll for a vanished parity tail](https://github.com/eliottcassidy2000/math/blob/d3d2b1d88ff38bbef253f382623e880f30fefb56/research/gilbreath_zero_parity_tail_extra_prime_rib_toll_20261214.md) gives 3m or 4m on actual primes after the first missing-prime length. The [bilateral triangular ramp](https://github.com/eliottcassidy2000/math/blob/cadbe7c89a2dcadb12f4a39ca6be99e4f1a83253/research/gilbreath_bilateral_toll_last_mark_20261214.md) keeps both sides cheap at odd lengths. Here is an exact scaled construction in the constant-parity class, including a sharp local wheel criterion for this specific ramp family. It treats v₂(length), not exact power-of-two lengths.

## Shared delayed toll

Let h=2^k, A=1 or 2, W an odd squarefree screening product coprime to 2m. Pick K≥2 such that C=A+2K−1 is 0 mod W. Make the positive base palindrome

    A, A+2, …, C−1, (C+1,C−1)^j, C−3, …, A.

Repeat each entry h times and multiply by m to obtain the physical half-gap tape. Its length is h times an odd number, so v₂(length)=k. All normalized gaps have constant parity. The two edge toll words are exactly A at depth zero, 2 at depth h, and zero elsewhere, in units of m. Indeed the normalized first difference divided by 2 is binary, with a one precisely at each block boundary. Over this binary alphabet subsequent absolute difference is XOR. In characteristic two (1+z)^(h−1) has all h coefficients equal to one; every h-input window of the boundary tape has one one. Thus the depth-h row is identically 2. Each rib pays exactly (A+2)m, and there is no earlier positive-depth payment because its first h slots are constant. This connects [dyadic defect lanes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-single-defect-dyadic-lanes.md) to the [paired dyadic rib counts](https://github.com/eliottcassidy2000/abstract-structures/blob/052fd2420c4d583b44676e3ed1d8776c976463d5/cards/marked-ray-escape/gilbreath-dyadic-joint-rib-toll.md): one delayed integer charge is invisible to every positive-depth parity bit.

## Exact finite-wheel criterion for long ascending limbs

Write Q(t)=t²+(A−1)t for the partial sums of the unduplicated ascending ramp. Prefix positions expressed in units of 2m, and with the starting translate omitted, lie in the two families F_u(t) and hT−F_u(t), 0≤u<h, where

    F_u(t)=h Q(t)+u(A+2t),
    T=2Q(K)−(C−1)+2jC ≡1−(A−1)²/2 (mod W).

The first family describes the ascent including the two alternating middle states, because each full middle cycle adds 2hC≡0. Reversing the palindrome gives the second. For any prime p|W, completing the square in both families shows that a screening translate s exists if the following test passes:

    Find c mod p such that both c+4u(u−h) and
    4h²−c+4u(u−h) are nonsquares for every u=0,…,h−1.

This uses c=h²(A−1)²−4hs; the two discriminants before adding 4u(u−h) sum to 4h² because of the displayed value of T. Here nonsquare excludes zero. If K≥p, the ascent contains all t classes at each u; the reflection does as well, so the test is then necessary. One common phase per prime handles both ribs and all block offsets. CRT joins the phases and then the independent reduced class modulo 2m.

Example: h=2, the test is equivalent (dividing by the square 4) to c',c'−1,4−c',3−c' all nonsquare. It fails at 3,5,7 and passes at 11 (c=6 in the undivided test). With A=1,K=11 and A=2,K=5 respectively, use s=2 and s=8 mod 11. Either middle can grow indefinitely, retaining exact paired tolls 3m and 4m respectively. The small-prime failures are for this stretched parabola family, not a no-go theorem for all parity-matched packets.

For each fixed h, the test passes at every sufficiently large p. Remove duplicate offsets within a family (u and h−u). The remaining affine forms have distinct roots for p>6h²: within each family they are distinct over the integers, and no two from opposite families can coincide since 4u(u−h) lies in [−h²,0]. Expanding the product of nonsquare indicators and using [André Weil's character-sum bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) on each nonempty squarefree product gives p/2^d+O_h(√p) choices, where d is the total number of distinct linear forms. Thus all sufficiently large-prime finite wheels are compatible at every fixed block scale. This is not a single all-primes-admissible tape: the turning point K uses the chosen W, and the construction remains a model, not an actual prime run or a wall bound.

## Replay

```js
function verify(h,a,p,K,j,s){
  const G=Array.from({length:K},(_,k)=>a+2*k);
  const B=[...G,...Array.from({length:2*j},(_,i)=>G.at(-1)+(i%2?0:2)),...G.slice(0,-1).reverse()];
  let A=B.flatMap(v=>Array(h).fill(v)),q=s; const L=[],R=[];
  for(const x of A){if(q%p===0)throw Error("wheel");q+=x;}if(q%p===0)throw Error("last");
  const len=A.length;
  while(A.length){L.push(A[0]);R.push(A.at(-1));A=A.slice(1).map((v,k)=>Math.abs(v-A[k]));}
  for(const E of [L,R])if(E.some((x,k)=>x!==(k===0?a:k===h?2:0)))throw Error("edge");
  return len;
}
console.log([verify(2,1,11,11,4,2),verify(2,2,11,5,4,8)]); // [58,34]
```
