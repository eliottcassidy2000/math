# Exact crossover for moving the strict mark in a dyadic three-start bank

The [scale-invariant triple-intersection calculation](https://github.com/eliottcassidy2000/math/blob/a10021047250c32fbd6afe32786f5cc18fcbe278/research/gilbreath_mixed_triples_dyadic_scale_invariant_defect.md) exhibits a reversal for the **union** of available addresses. The reversal has a closed phase boundary. At depth 2^k, put the three starts at (0,2^a,2^(a+1)), 0≤a≤k−2. Cap 0 permits no borrows, cap 1 permits at most one. Define Δ as the address-union size for caps 011 minus that for caps 101, summed over rows 0≤u<2^k. Then:

    a=0:  Δ = (3^(k−2)−1)/2;
    a≥1:  Δ = 3^(a−2) [3^(k−a)−a−5].

Thus the middle strict mark minimizes this union for small strides. The flank wins precisely when a+5>3^(k−a), with at most one tie in the nontrivial dyadic range for each k. The first flank win is depth 128 at stride 32, with Δ=−27. The positive-stride-exponent ties occur exactly at k=3^n+n−5, a=3^n−5, n≥2 (first k=6,25,80). Adjacent starts also tie at depth 4. The sign is for the formal dependency bank; it is not a comparison of actual prime overflows.

## Difference of two overlaps

Write U_k for strict/strict overlap, J_k for loose/loose and K_k for mixed, as in the [two-output exact recurrence](https://github.com/eliottcassidy2000/math/blob/2a5571/research/gilbreath_mod8_two_output_carry_bank_exact_extremizers_20261215.md). These are counts aggregated over rows and integer addresses. Reflection in each Pascal row gives symmetry in the signed shift. The needed mixed recurrences are

    K_k(2s)=3 K_(k−1)(s);
    K_k(1)=K_(k−1)(0)+K_(k−1)(1)+3^(k−2)    (k≥2).

For the even shift, odd rows give two lanes and even rows one: the strict mask rejects any odd position in an even row. For shift one, odd rows give the two smaller mixed gaps 0 and 1. In the even rows only 4w+2 can support an odd loose site, necessarily 4j+1 with j strict in row w; for the orientation with strict position on its left the neighbor is 4j and also strict. Thus the last summand is exactly the total strict mass at depth 2^(k−2). Starting with K_1(1)=1 and using K_k(0)=3^k gives K_n(1)=2·3^(n−1)−1. Combining with the known J_n(1) yields

    J_n(1)−K_n(1) = ((2n+1)3^(n−2)−1)/4.

At each even-shift recursion only J has the extra odd–odd term. For shift 2^a, iterate it using U_k(2s)=3U_(k−1)(s). Each of the a−1 extra terms contributes the same value 3^(a−2) U_(k−a)(1). Hence, with n=k−a,

    D_k(a) := J_k(2^a)−K_k(2^a)
       = 3^a [J_n(1)−K_n(1)] + max(0,a−1) 3^(a−2) U_n(1).

Insert U_n(1)=(3^n−1)/2. Inclusion-exclusion gives Δ = D_k(a+1)−D_k(a)+3^(k−2), by the triple defect in the first link. For a≥1 the terms proportional to 3^(k−2) in the difference of D cancel, leaving −(a+5)3^(a−2); for a=0 it is −(3^(k−2)+1)/2. This proves the claimed two formulas. The crossover condition is monotone in a for fixed k because 3^(k−a) strictly decreases and a+5 strictly increases.

The useful general lesson is that a scale-invariant triple defect need not control selection: short-gap versus long-gap **mixed precision** overlaps can cancel the entire leading part of the triple term. Compare our [single-layer marked bank](https://github.com/eliottcassidy2000/math/commit/c8ae13044ff305bf27ac7466a3df2713a134312a) and the [Krawtchouk tiling-correlation audit](https://github.com/eliottcassidy2000/math/commit/42db801415249170d6d1f5a8c6b90b0d597f7440); neither determines this two-cap union. The [Gilbreath problem docket](https://github.com/eliottcassidy2000/each-problem/tree/main/gilbreath) still requires a consecutive-prime argument for the prime-2 boundary.

## Replay

Direct union enumeration using popcount valuations, 45 pairs of exponents through depth 1024, with negative shifted addresses included.

```js
function audit(){
 const pc=new Uint8Array(1024);for(let j=1;j<pc.length;j++)pc[j]=pc[j>>1]+(j&1);
 let count=0;
 for(let k=2;k<=10;k++)for(let a=0;a<=k-2;a++){
  const h=2**a,N=2**k;
  let F=0,M=0;
  for(let u=0;u<N;u++){
   const v=j=>j<0||j>u?99:pc[j]+pc[u-j]-pc[u];
   for(let j=-2*h;j<=u;j++){
    const x=v(j),y=v(j+h),z=v(j+2*h);
    F+=+(x===0||y<=1||z<=1);
    M+=+(x<=1||y===0||z<=1);
   }
  }
  const D=a===0?(3**(k-2)-1)/2:3**(k-2)-(a+5)*3**(a-2);
  if(F-M!==D)throw Error([k,a,F,M,D]);
  count++;
 }
 return count;
}
console.log(audit());
```
