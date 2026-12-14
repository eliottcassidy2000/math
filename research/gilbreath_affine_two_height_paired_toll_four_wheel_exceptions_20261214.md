# Four exact wheel exceptions for paired cheap two-height runs

Start with the [two-bit paired atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/371600abe2fbe0a2b4180a555f0ce6c41edf90f6/abstract-concepts/gilbreath-dyadic-two-bit-rib-atlas.md), its [17→2→0 proof](https://github.com/eliottcassidy2000/math/blob/1f1cec969440c1d4b35105c68fb8c516a7c881d7/research/gilbreath_dyadic_paired_three_toll_binary_wheel_20261214.md), and [the single-rib same-parity result](https://github.com/eliottcassidy2000/math/blob/e3e041f16bbb8ea8200dae500cc4eeeee373e787/research/gilbreath_bounded_same_parity_second_extra_prime_toll_20261214.md).

Let the positive inside half-gaps be m times numbers in {a,a+d}, with a,d positive, and let their width be a power of two. A normalized staying toll A is the sum of the first entries down the inside absolute-difference triangle from one end. Write the normalized gap as a+d b_i, b_i∈{0,1}. Its first entry is a+d b_0, while every positive-depth entry is d times the corresponding difference of b; hence A=a−d+d B, where B is the normalized staying toll for the {1,2} lift 1+b. This holds from either end, with or without reflections of the exterior rib; the quantity here is the sum of the drivers, not the signed drop after a reversal. The atlas applies to both B≤3 exactly when both A≤a+2d.

Assume m and d are coprime to 35. For every dyadic length ≥32, an interior packet can avoid the wheel {5,7} with both A≤a+2d **if and only if 35 divides at least one of a, a+d, 2a+d, 4a+d**. Here avoiding the wheel means that the shifted positions of the named run primes can all be made nonzero modulo 5 and modulo 7. This is not realizability as consecutive primes. In all other residue classes, any actual run of that form above 7 has at least one toll ≥a+3d, times m in physical units.

## Finite check at width 32, then all dyadic lengths

Put r_p=a/d mod p. Dividing position differences by 2md modulo p, the moves are r_p+b. A candidate survives p precisely if its cumulative positions (include the initial zero) fail to fill all p residues. At width 32 the counts of common survivors are:

    r5 \ r7   0 1 2 3 4 5 6
         0     1 0 0 0 0 0 0
         1     0 0 0 0 0 2 0
         2     0 0 0 8 0 0 0
         3     0 0 0 0 0 0 0
         4     0 0 0 0 0 0 1

The first 32 sites of an atlas word of greater dyadic width remain in the atlas: set higher address bits to zero in the inverted parity word. So the same four pairs are necessary at every greater dyadic width. They are sufficient for the interior wheel, by explicit packets. For (0,0) use all b=0; for (4,6) all b=1. For (2,3) alternate b=0,1, repeating a two-gap block of mass zero modulo each prime. For (1,5) repeat b=(0,1,0,0); its four-gap mass is zero for each prime and a period visits at most four residues. The atlas contains these periodic words; independent allowable shifts combine by CRT. The four residue-pair conditions are exactly the four divisibilities, not combinations in which different masses vanish at the two primes.

## Same-parity examples and replay

At (a,d)=(2,2), r=(1,1), where the width-eight wheel already has no candidate. At (1,2), r=(3,4), width eight has two survivors, both periodic with a single 3 in each four gaps, but at width sixteen the same sieve has no candidate. Thus an actual prime run above 7 with 5,7 absent from m has at least one driver bill ≥8m for {2m,4m} on dyadic lengths ≥8, or ≥7m for {m,3m} on dyadic lengths ≥16. These complement the individual lower bounds from the single-rib argument; they are not wall bounds.

```js
function atlas(n) {
  const T=[[],[0]];
  for(let a=1;a<n;a*=2) {
    T.push([a],[0,a]);
    for(let b=2*a;b<n;b*=2) T.push([0,a,b],[0,a,a+b],[0,b,a+b]);
  }
  return T;
}
function keep(n,p,r,S) {
  let z=0, seen=1;
  for(let i=0;i<n;i++) {
    let bit=0;
    for(const x of S) if((i&x)===x) bit^=1;
    z=(z+r+1-bit)%p; seen|=1<<z;
  }
  return seen!==(1<<p)-1;
}
function count(n,a,b) {
  return atlas(n).filter(S=>keep(n,5,a,S)&&keep(n,7,b,S)).length;
}
for(let r=0;r<5;r++) for(let s=0;s<7;s++) {
  const ans=({"0,0":1,"1,5":2,"2,3":8,"4,6":1})[[r,s]]??0;
  if(count(32,r,s)!==ans) throw Error("wheel");
}
if(count(8,1,1)!==0 || count(8,3,4)!==2 || count(16,3,4)!==0) throw Error("same parity");
```
