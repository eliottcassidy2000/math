# Sparse-site restriction of the 30-wrap absolute code

For the [30-mask absolute superposition board](https://github.com/eliottcassidy2000/math/blob/5f85176a8e0f5cccbaa214a51edbf21fa05f35ee/research/heraclitus_collatz_thirty_wrap_absolute_two_fault_global_optimum_20261216.md), restrict the ten input sites to the sparse triple 2,5,7 (zero-based). The number of physical queries touching this triple in any distance-d bank is at least **ceil(5d/2)**. This is the sharp bound for the restriction with unlimited copies of a mask. At distance five it is also attained inside a globally optimal 24-cell physical bank.

The nonzero restrictions of the masks are 4,32,36,128, with multiplicities x,y,w,z respectively. No mask touches site 7 together with either of the others. The only mask touching both 2 and 5 is 36. Testing the three singleton input differences and the pair {2,5} gives

    x+w ≥ d, y+w ≥ d, x+y ≥ d, z ≥ d.

These inequalities fully describe the restriction: adding site 7 to any difference adds z to its response weight. Adding the first three bounds gives 2(x+y+w)≥3d. The total is therefore at least ceil(5d/2). Set x=floor(d/2), y=ceil(d/2), w=ceil(d/2), z=d to attain this for the restricted model.

At d=5, equality means z=5 and (x,y,w) is exactly one of (3,3,2), (2,3,3), (3,2,3). Thus a bank attaining the sparse-site quota must jointly repeat **mask 36 itself** at sites 2 and 5; independent repeats in the two sites cannot substitute for it at this quota. Site 7 necessarily needs a separate repeat. The [known 24 literal products](https://github.com/eliottcassidy2000/math/blob/f5403bb3cb622db1ef1919bf926405bc1b3b39a8/research/collatz-30-wrap-absolute-two-fault-pinned-augmentation.md) have (3,3,2,5), including 11 queries invisible to all three sparse sites. This does not assert that every other 24-cell optimum has 13 touching queries or repeats the joint mask.

```js
const A=[1,257,3,5,9,2,18,10,530,258,386,4,36,260,8,520,72,584,16,144,80,208,48,32,96,64,128,256,768,512];
const B=[1,5,9,10,530,386,36,260,72,584,144,48,96,128,768,1,3,386,36,260,520,584,208,48];
const S=4|32|128,H=x=>x&S;
const T=[...new Set(A.map(H))].sort((a,b)=>a-b);
if(T.join()!=="0,4,32,36,128"||A.filter(x=>H(x)===36).join()!=="36")
 throw Error("restriction alphabet");
if(T.map(x=>B.filter(a=>H(a)===x).length).join()!=="11,3,3,2,5")
 throw Error("physical witness multiplicities");
```
