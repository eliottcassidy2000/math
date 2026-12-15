# The second low-area partition correction at every binary density

[Fermat's all-density first correction](https://github.com/eliottcassidy2000/math/blob/3f5c15ef2c0d12235a7e328ff5033e949c446118/research/marked-smith-binary-low-area-first-correction-all-densities.md) replaces the coprime semigroup proof with cyclic gap comparisons. One layer further, the same circular model has exactly four candidate exclusions and all four have simple conditions.

Let k≥3 be the smaller shore, l≥k the larger, m=floor(k/2), and h=m+2 the area above minimum. The number of marked lightest-prefix binary words at this area is
```
    p(h) − 1 − [k is even] − [l<2h] − [l=k and k is even].
```
Here p is the ordinary partition number. In order, the subtracted shapes are (h), (h−1,1), (1^h), and (2,1^(h−2)). All are distinct since h≥3 (at h=3 the potentially coincident middle/last shapes are both inactive). For example, at the equal-shore density k=l=8, the 11 partitions of h=6 leave seven words; for k=8,l≥12 they leave nine. No gcd hypothesis is used.

## Direct marked-gap proof

Take k to be the number of ones, using reverse-complement if necessary; that operation preserves height above the minimum. As in [the cyclic-gap dictionary](https://github.com/eliottcassidy2000/math/blob/7df05886473886942676574b1551fbb04289498a/research/marked-smith-binary-three-four-five-ones-area-enumerators.md), put e_i=d_(i+1)−1 for 1≤i<k, E=Σe_i and d₁=1+l−E. The marked prefix must maximize each circular r-gap sum at the marked cut. The partition height is h=Σ i e_i. Since h≤l and h≤k at this layer, all partitions are eligible gap lists except the single part h if h=k. That occurs only at k=3,4 and is the first exclusion already.

**Blocks missing d₁.** Their increment beyond the r elementary units is at most E, while the prefix increment is at least l−E. Thus only E≥m+1 can threaten. If E=h, all parts are one; it fails exactly when l<2h, by comparing d₂ to d₁. If E=h−1=m+1, the partition is (2,1^(h−2)). For l=2m=k, comparing d₂ to d₁ already fails. Otherwise l≥2m+1: the r=1 prefix has increment at least m, matching the largest other single increment, and every r≥2 prefix has increment at least (l−E)+m≥2m≥m+1=E. No other blocks missing d₁ can fail.

**Blocks crossing the mark.** A competing r-block with d₁ but different from the prefix uses s≥1 gaps on the left and r−1−s on the right. To beat the prefix it must gain a positive e_j with j≥k−s. The prefix cannot already see every positive e, so some positive e_i also has i≥r≥s+1. Then i+j≥k+1. They must be the same index because two distinct positive increments would already cost more than h. The common index is at least m+1. This leaves only the single part h, or the part J=m+1 together with a unit part. Whenever the single part h exists it fails: take s=k−h and r=s+1≤h, so it is in the opposing block but not the marked prefix.

In the remaining shape (J,1) the gained e_J=1 only creates a strict advantage if the opposing block also retains the unit part e₁, which the prefix ordinarily sees. Since s≤r−1 and r≤J for a prefix missing J, the unit part cannot come from the left wrap. It must survive on the right. This is exactly the feasibility condition
```
    s ≥ k−J,    s+2 ≤ r ≤ J.
```
It is satisfiable iff 2J≥k+2, i.e. iff k is even. These two types of competing blocks exhaust the condition.

This agrees with the prior [coprime Ferrers reflection result](https://github.com/eliottcassidy2000/math/blob/1e3f112f0f82c94c6939c1b3803ad45cc2790385/research/heraclitus_binary_smith_low_area_partitions_first_correction_20261215.md) at the previous layer. Here the test works at noncoprime densities without identifying numerical semigroup coordinates. It counts a cyclic-order model, not the actual Project 11 quotient.

## Exact replay

The code generates partitions, tests every literal circular gap comparison, and checks the list of rejected shapes, not just its size.
```js
function parts(h,M,cb,v=[]){
 if(h===0){cb(v);return;}
 for(let j=Math.min(h,M);j>=1;j--)parts(h-j,j,cb,v.concat(j));
}
let tested=0;
for(let k=3;k<=26;k++)for(let l=k;l<=k+10;l++){
 const m=Math.floor(k/2),h=m+2;
 const cases=[ [h], ...(k%2===0?[[h-1,1]]:[]), ...(l<2*h?[Array(h).fill(1)]:[]), ...(l===k&&k%2===0?[[2,...Array(h-2).fill(1)]]:[]) ];
 const fail=cases.map(x=>x.join(",")).sort(), got=[];
 parts(h,h,part=>{
  const e=Array(k).fill(0);
  if(part.some(x=>x>=k)){got.push(part.join(","));return;}
  for(const x of part)e[x]++;
  e[0]=l-part.length;
  const d=[...e,...e].map(x=>x+1),P=[0];for(const x of d)P.push(P.at(-1)+x);
  for(let r=1;r<k;r++)for(let j=1;j<k;j++)if(P[j+r]-P[j]>P[r]){
    got.push(part.join(","));return;
  }
 });
 if(String(got.sort())!==String(fail))throw Error(JSON.stringify({k,l,got,fail}));
 tested++;
}
console.log(tested);
```
