# What endpoints 8 and 9 can see in the square-sum Rule 90 test

The [square-sum reflection archive](https://github.com/eliottcassidy2000/math/blob/e34a31e05585719a17565c1ab8acc35c44db7054/01-canon/theorems/THM-4510-sum-graphs-as-reflection-orbits-pythagorean-zigzags.md) gets the first Hamilton path from the (3,4,5) triple. The [343-site lift](https://github.com/eliottcassidy2000/math/blob/5c7c02f80604e60d0145f623c6cc757cc2cddd8a/05-knowledge/results/square15_endpoints_and_343_split_clock_20261209.md) distinguishes 8, a fixed point of one reflection, from 9, exposed by deleting zero. The [Gauss–Pascal staircase](https://github.com/eliottcassidy2000/math/blob/29a227c5699e45cb1f2e3036cfbc7bc905dc0f42/research/gauss_pascal_sierpinski_phase_staircases_spheroids_20261214.md) distinguishes support from parity. Combining the first two with Rule 90 gives a new, exact endpoint comparison, not another identification based just on the numbers 8 or 9.

**Result.** On the full 15-vertex square-sum graph, let each bit update to the XOR of its neighbors. The endpoint 8 sees the entire initial binary state from its first 15 readings. Endpoint 9 sees 14 independent bits; its one-dimensional blind spot is the mask on square-sum labels **{1,6,8,10}**, invisible to 9 for all time. The extra square chord 1–3 creates a persistent period-30 mode, whereas the chord-free 15-site Rule 90 path dies after 15 ticks. This is a synthetic boundary observer, not the actual prime-gap evolution.

## Path, chord, and which endpoint is blind

In path order the labels are

    8 1 15 10 6 3 13 12 4 5 11 14 2 7 9.

The complete graph with an edge when distinct labels sum to a square has exactly the 14 path edges and chord 1–3, between positions 1 and 5 in zero-based path order. The following two facts hold more generally on the synthetic path P_N with the same chord, N≥6 (the longer graphs are not asserted to be consecutive-label square-sum graphs).

* **Right endpoint:** it always has observability rank N−1. The tail coordinate vectors at positions 5,…,N−1 are in the span generated from the right endpoint by powers of adjacency: on that tail each step recovers the next vector. Applying adjacency to the vector at 5 and removing the already known tail term gives v=e_1+e_4. On positions 0,…,4 the remaining graph is a five-site path; any coupling back into position 5 can be removed. For its adjacency B, the four vectors
  v, Bv=e_0+e_2+e_3, B²v=e_2+e_3+e_4, B³v=e_1+e_2+e_4
  are independent. The remaining direction is precisely u=e_0+e_1+e_3+e_4. Directly Au=u and u vanishes at the right endpoint, so there can be no fifteenth independent read at N=15. The left endpoint reads that mode immediately.
* **Left endpoint:** it has full rank iff N is neither 1 mod 3 nor 1 mod 5. Work over an algebraic closure of F₂. Any nonzero permanently invisible invariant subspace contains an eigenvector, so it suffices to test eigenvectors with v_0=0. The endpoint equations give v_1=0, v_2=v_5=a≠0, v_3=λa, v_4=(λ²+1)a and then λ³=1. Normalize a=1. At λ=1 the tail beginning with (v_5,v_6)=(1,1) has zeros exactly at indices 1 mod 3. At a primitive cube root it begins (1,0), and the order-two path recurrence gives repeating tail (1,0,1,λ,λ), with zeros exactly at indices 1 mod 5. The far end imposes v_N=0, proving both directions. Over F₂ the assertion follows by extension of scalars, which preserves rank. In particular N=15 is observable at 8, and among N=2^s−1 (s≥3) the left endpoint is fully observable exactly for even s.

## What the unused square chord changes

Let P_j(X) denote the characteristic polynomial over F₂ of the j-site unchorded path. It obeys P_j=XP_(j−1)+P_(j−2), P_0=1, P_1=X. Reflection pairs all nonsymmetric matchings on an odd path, so P_(2k+1)=X P_k² and P_15=X^15. Also an endpoint is cyclic on an unchorded path by successive elimination. Thus its graph Rule 90 has exact nilpotence index 15.

In a determinant over F₂, orientation-reversing cycles of length ≥3 cancel, leaving the matching polynomial. Matchings using the chord leave paths of sizes 1,3,9. Hence the actual square-sum characteristic polynomial is

    C = P_15 + P_1 P_3 P_9
      = X^5 (X+1)^2 (X^4+X+1)^2.

The resolvent (XI−A)^−1 gives the following exact transfer numerators over common denominator C:

| Source and reader (square-sum labels) | Numerator |
|---|---|
| 8 to 8 | X^14+X^4+1 |
| 8 to 9 (or 9 to 8) | 1+X^3 |
| 9 to 9 | X^14+X^10+X^4+1 |

Diagonal cofactors delete the indicated endpoint and again count matchings. For the off-diagonal cofactor, the endpoint-to-endpoint chain can be the full path (empty complement) or the shortcut through chord 1–3 (a 3-site complement, polynomial X³). This is an explicit distinction between the physical Hamilton path and the extra arc. The first possible signal from 8 to 9 moves from tick 14 to tick 11. The unit-root factor (X+1) has multiplicity two in the 8-to-8 reduced denominator, one in the cross read, and zero in the 9-to-9 read. A self-pulse does not necessarily see the full observable space.

The quartic X⁴+X+1 is irreducible (no linear roots or quadratic divisor) and its roots have order 15: order 3 is impossible and the degree-four order-five polynomial is different. Its square thus has period 30 in characteristic two. The quartic square and the X⁵ factor survive in all three transfer denominators, so all three scalar pulse reads have preperiod 5 and exact eventual period 30.

## Relevance to Gilbreath

In the [signed wall observers](https://github.com/eliottcassidy2000/math/blob/44f8e8cde2e108e2ec5491eb46aff9585416a41d/research/gilbreath_mod32_joint_pair_cubic_certificate_one_cut_20261214.md), a seemingly small extra coupling can be invisible to a preferred observer and still change the full dynamics. Here that distinction has a literal 15-vertex arithmetic fixture: deleting the unused chord is harmless for the Hamilton path but not for binary evolution; reading the opposite endpoint loses a physical four-label mode. The original prime-gap triangle does not have this chord. Thus the period-30 recurrence neither bounds a prime difference run nor supplies a Gilbreath counterexample.

## Replay

```js
function graph(n,extra=true){
 const A=Array(n).fill(0n);
 function edge(i,j){A[i]^=1n<<BigInt(j);A[j]^=1n<<BigInt(i);}
 for(let i=0;i+1<n;i++)edge(i,i+1);if(extra)edge(1,5);return A;
}
function step(A,v){let w=0n;for(let i=0;i<A.length;i++)if(v>>BigInt(i)&1n)w^=A[i];return w;}
function cyc(A,s){
 const basis=new Map();let v=1n<<BigInt(s);
 for(let i=0;i<=A.length;i++,v=step(A,v)){
  let w=v,p=1n<<BigInt(i);
  while(w){const j=w.toString(2).length-1;
   if(!basis.has(j)){basis.set(j,[w,p]);break;}
   const b=basis.get(j);w^=b[0];p^=b[1];
  }if(!w)return [i,p];
 }
}
const labels=[8,1,15,10,6,3,13,12,4,5,11,14,2,7,9],A=graph(15);
for(let i=0;i<15;i++)for(let j=i+1;j<15;j++){
 if(Boolean(A[i]>>BigInt(j)&1n)!==Number.isInteger(Math.sqrt(labels[i]+labels[j])))throw Error("edge");
}
for(let n=6;n<=127;n++){
 const B=graph(n);
 if(cyc(B,n-1)[0]!==n-1||(cyc(B,0)[0]===n)!==(n%3!==1&&n%5!==1))throw Error("rank "+n);
}
const C=0b1010001000100000n;
if(cyc(A,0)[1]!==C||cyc(graph(15,false),0)[1]!==1n<<15n)throw Error("characteristic");
for(const [i,j,terms] of [[0,0,[14,4,0]],[0,14,[3,0]],[14,14,[14,10,4,0]]]){
 let num=0n,v=1n<<BigInt(i);
 for(let t=0;t<15;t++,v=step(A,v))if(v>>BigInt(j)&1n)num^=C>>BigInt(t+1);
 if(num!==terms.reduce((s,e)=>s^(1n<<BigInt(e)),0n))throw Error("transfer");
}
```
