# Same-scale affine slope rigidity at k+l−1, and sharp actual five-prime collisions

Extends [Euler's actual boundary witnesses](https://github.com/eliottcassidy2000/math/blob/4478b42c1869dc4d7b3044856309b6b560f7122d/research/euler-gilbreath-shore-rigidity-sharp-prime-examples.md) and our [divisor staircase classification](https://github.com/eliottcassidy2000/math/blob/ade61507f05ac29bee0e0ef7330884bc49c3a3f8/research/gilbreath-shore-rigidity-exact-boundary-divisor-staircases.md). A key extra distinction is that two literal binary-collapse representations of the same nonzero integer row cannot have unequal scales. This yields much earlier rigidity than the ordinary kl bound.

## 1. A same-scale diagonal bound

Suppose a raw word has representations
```
x_i=M i+c b_i+u = M' i+c b'_i+u',
b_i∈{0,...,k−1}, b'_i∈{0,...,l−1}, c>0.
```
If M≠M', subtract at successive indices: (M'−M)/c is a nonzero integer. Subtract at the two extreme indices to get
```
|(M'−M)/c|(n−1) ≤ k+l−2.
```
Hence **n≤k+l−1**, rather than kl. At equality the slope difference is ±c, and both paired endpoint symbols must be opposite extremes. Choose orientation M'=M+c. Then necessarily
```
b_i−b'_i=i−(l−1),
b_0=0, b'_0=l−1, b_(n−1)=k−1, b'_(n−1)=0.
```
Every possible pair along this marked diagonal is listed exactly by choosing b_i in the interval [max(0,i−(l−1)), min(k−1,i)], then recovering b'_i deterministically. In particular for k≥l the number of pairs before requiring fully used shores is
```
((l−1)!)² · l^(k−l+1).
```
This is the other natural board: the unrestricted alternate-slope comparison is a Cartesian rectangle, whereas the same-scale comparison is its ascending diagonal cut through successive rank layers. This explains the sum bound versus the product bound.

If both carriers have a nonzero literal binary third row, its nonzero value uniquely identifies c, so this same-scale theorem applies automatically. For k=l, two genuine literal k-shore models are slope-rigid once n≥2k. For k=3 this means six raw sites suffice to recover the slope among *all other genuine three-shore binary-collapse carriers*, not just exclude a two-shore fit. At n=9, the 64 actual-prime witnesses therefore have unique literal three-shore descriptions at their own scale (up to irrelevant additive origin).

## 2. Sharp shape examples for every k≥3

For k=l, n=2k−1, the word b_i=floor(i/2) and its alternate b'_i=k−1−ceil(i/2) both use all k symbols. Their second curvature is constantly1, giving the zero third row. Perturb one odd interior index j (1≤j≤2k−3) by increasing both b_j and b'_j by 1. Both remain in their allowed interval, each old symbol remains present (it had a duplicate), and the equality of affine representations persists.

The second signed differences near j had alternating signs; the perturbation reverses the central one and turns the neighboring ones to zero. Their magnitudes are now either0 or1. At least one consecutive magnitude changes, so the literal binary third row is **nonzero**. Thus the same-scale bound is attained for each k≥3 even in the nonzero binary-collapse class, not merely the zero case. The construction is a finite shape result, and we do not claim actual prime occurrence at every k.

## 3. Three-shore boundary on actual primes

At k=l=3, n=5, the fully used diagonal pairs with nonzero binary third row are exactly these six oriented pairs:
```
00012  21000   11
01112  22100   11
00212  21200   11
01022  22010   11
00122  21110   11
01222  22210   11
```
For unit scale c=1, four of these are inadmissible mod3 for every M. The two that remain require M≡1 mod3. Both have actual consecutive-prime witnesses at M=4 (so the alternate slope is5):
```
3491,3499,3511,3517,3527       b=00212, b'=21200
30661,30671,30677,30689,30697  b=01022, b'=22010
```
Their literal third row is exactly (1,1). Their half-offsets satisfy x=M i+b_i= (M+1)i+b'_i−2. Every intervening integer is checked by trial division. Thus even among fully used three-shore carriers whose integer heights are binary and nonzero, five sites do not determine the slope; six do. Unlike the earlier 683 example, the two carriers here have the *same* unit scale, and neither can be silently compressed to two shores: the only nonrigid two-shore targets at length five were 00.

## Replay
```js
const K=b=>b.slice(2).map((v,i)=>Math.abs(v-2*b[i+1]+b[i]));
const R=b=>{let w=K(b);return w.slice(1).map((v,i)=>Math.abs(v-w[i]))};
for(let k=3;k<=50;k++){
 let n=2*k-1,b=Array.from({length:n},(_,i)=>Math.floor(i/2));b[1]++;
 let b2=b.map((v,i)=>v-i+k-1),y=R(b);
 if(new Set(b).size!==k||new Set(b2).size!==k||b2.some(v=>v<0||v>=k)||y.some(v=>v>1)||!y.some(Boolean))throw Error("sharp shape "+k);
}
let found=[];for(let z=0;z<243;z++){
 let b=Array.from({length:5},(_,i)=>Math.floor(z/3**i)%3),b2=b.map((v,i)=>v-i+2),y=R(b);
 if(new Set(b).size===3&&new Set(b2).size===3&&b2.every(v=>v>=0&&v<=2)&&y.every(v=>v<=1)&&y.some(Boolean))found.push(b.join(""));
}
if(found.length!==6)throw Error("boundary");
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true}
for(let [p,b] of [[[3491,3499,3511,3517,3527],[0,0,2,1,2]],[[30661,30671,30677,30689,30697],[0,1,0,2,2]]]){
 for(let n=p[0];n<=p.at(-1);n++)if(prime(n)!==p.includes(n))throw Error("prime");
 if(p.some((v,i)=>(v-p[0])/2!==4*i+b[i])||R(b).join("")!=="11")throw Error("carrier");
}
```

Historical dictionary: the earlier binary matrix split across a common diagonal now changes the product kl threshold to the sum k+l−1 when a shared scale is enforced; the 1/8 modular table wedge yields a literal slope-difference register; the 3→5 microcosm is the exact five-site ambiguity on actual consecutive primes, with the sixth site resolving it. This is the same-frame comparison principle sought for arithmetic tensors: retaining a common unit at all local views can dramatically reduce ambiguity. It does not prove the infinite Gilbreath left wall.

Finally, for the nine-site 64-word bank even an alternate scale cannot create a second slope with at most three residual values: the complete-board classification applies at k=l=3, giving only 012012012 and 000111222 (and complements) as possible nonrigid raw words. None occurs in the published bank. This is checked directly on its 64 supplied ternary words. Thus all 64 have a unique affine slope among any representations with at most three residual values, not merely at fixed scale.
