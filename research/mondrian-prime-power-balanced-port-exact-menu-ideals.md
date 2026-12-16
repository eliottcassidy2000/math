# Balanced prime-power port menus are exactly odd-divisor ideals

The [balanced register and Pell switch](https://github.com/eliottcassidy2000/math/blob/d651f6af261222866ec0b895cd51c3de26a3828e/research/mondrian-balanced-port-minimum-area-and-pell-unit-switch.md) fixes the driver drop h and requires upper drops a<b satisfying 1/a+1/b=1/h. Here the driver is h=p^k, with p prime. Programming the common tile area gives arbitrary menus of one exact type, without adding any seams. This is an arithmetic register, not yet a tiling or a loaded gate.

Write a=h+u, b=h+h²/u with 0<u<h and u|h². Because u is a power of p, every setting is uniquely indexed by d∈{1,…,k}, with
```
u=p^(k−d),    a=p^(k−d)(1+p^d),    b=p^k(1+p^d).
```
For T a multiple of h, integrality of all three widths is equivalent to 1+p^d dividing T/h. Hence whenever e is selected, every d dividing e with e/d odd is also selected. Temporarily ignore swapped-side congruence.

**Every such ideal occurs.** For a set E of desired generator indices, set T₀=h lcm_{e∈E}(1+p^e), with the empty lcm equal to one. For each d≥1 there is a prime power q^a dividing 1+p^d for which p has order exactly 2d modulo q^a. For d≥2 this follows from the primitive divisor theorem applied to p^(2d)−1 ([Zsigmondy's original paper](https://zenodo.org/records/2131326)), except (p,d)=(2,3), where 9 has order 6. For d=1 use an odd divisor of p+1 when available; otherwise p+1 is a power of two at least four and p has order two modulo p+1. If 1+p^d divides the lcm, this prime power must divide at least one generating term; its order then forces e/d to be an odd integer. Conversely that relation implies 1+p^d divides 1+p^e. This proves that the exact integral settings are the odd divisors of E.

One can guarantee noncongruence without changing a selected menu: multiply T₀ by a prime greater than every candidate pair product among h,a,b and greater than 1+p^k. It cannot divide any candidate 1+p^d, so introduces no additional settings. Distinct drops eliminate same-orientation collisions, and the new area is too large to equal any swapped product. Thus every ideal occurs as a *noncongruent* menu. Conversely a noncongruent menu with collisions already filtered at an arbitrary T need not be an ideal; the claim of exact necessity concerns the integral menu or the collision-free scale just constructed.

## Exact number of independently programmable probes

All indices d>k/3 are incomparable in odd divisibility, so every Boolean pattern on those named settings is obtained, possibly with extra settings at lower indices forced by the ideal. No larger probe set can have this property for integral menus: two comparable probes prohibit one singleton pattern, and the partition into chains d,3d,9d,… rooted at indices not divisible by 3 puts at most one probe in each chain. These chains number k−floor(k/3), exactly the size of the top band. For p=2, k=5, selecting generator indices 4 and 5 gives exactly the integral settings 1,4,5: 1 piggybacks on 5, but 2 and 3 do not appear.

The area has bit length O(k² log p): the lcm is bounded by the product of its terms, every pair product is O(p^(3k)), and Bertrand's postulate gives a suitable extra prime of comparable size. This is a constructive arithmetic analogue of the shared-wheel menus; it does not prescribe placement of the witness shapes or implement fanout.

## Replay
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
let n=0;
for(const p of [2n,3n,5n,7n,11n])for(let k=1;k<=9;k++)
 for(let mask=0;mask<2**k;mask++){
  const E=Array.from({length:k},(_,i)=>i+1).filter(d=>mask>>(d-1)&1);
  let Q=1n;
  for(const e of E){const a=1n+p**BigInt(e);Q=Q/gcd(Q,a)*a;}
  for(let d=1;d<=k;d++){
   const yes=Q%(1n+p**BigInt(d))===0n;
   if(yes!==E.some(e=>e%d===0&&(e/d)%2===1))throw Error('ideal');
  }
  n++;
 }
if(n!==5110)throw Error(n);
```
