# The first partition correction at every binary density

[Heraclitus's first low-area correction](https://github.com/eliottcassidy2000/math/blob/1e3f112f0f82c94c6939c1b3803ad45cc2790385/research/heraclitus_binary_smith_low_area_partitions_first_correction_20261215.md) assumes coprime density and uses reflection in a two-generator numerical semigroup. A gap-composition argument removes coprimality and identifies both excluded partitions directly.

Let k=min(number of ones, number of zeros)≥3, l=max, and m=floor(k/2). Count marked lightest-prefix words at h above the minimum area. For 0≤h≤m the count equals the ordinary partition number p(h). At h=m+1 the exact count is
```
p(h) − 1 − [l < 2h].
```
Thus in addition to the familiar coprime even consecutive case, the equal-shore noncoprime case loses the second shape for either parity. For example, (k,l)=(5,5) has three marked words at h=3 minus two exclusions, hence exactly one, while (5,6) has two. No coprimality or asymptotic hypothesis is needed.

## Proof

Reverse-complement as needed to make k the number of ones; it preserves the deficit from the appropriate edge. Use the [marked cyclic gaps](https://github.com/eliottcassidy2000/math/blob/7df05886473886942676574b1551fbb04289498a/research/marked-smith-binary-three-four-five-ones-area-enumerators.md) d₁,…,d_k. Put e_i=d_(i+1)−1 for 1≤i<k, and E=Σe_i, so d₁=1+l−E. The area above its minimum k(k−1)/2 is h=Σ i e_i. Every partition of an h in the stated range gives a unique positive gap list, because h<k and E≤h≤l.

The lightest-prefix condition is that the first r gaps maximize every circular r-gap sum. For a block not containing d₁, its sum is at most r+E, while the prefix is at least r+l−E. Hence all those tests pass when 2E≤l. In the indicated range the only way 2E>l is at h=m+1, l<2h, and E=h: the partition into h unit parts. It fails already at r=1, since d₂>d₁.

A circular block containing d₁ but different from the prefix takes s≥1 gaps to its left and r−1−s to its right. It loses a tail segment among the first r−1 post-mark gaps and gains the last s. If gained increments beat the lost ones, some positive e_j occurs in the last s, so j≥k−s. If the prefix already sees every positive e, the competing block cannot beat it. Thus a positive e_i outside the first r−1 is also necessary, with i≥r≥s+1. Consequently i+j≥k+1. Distinct i,j are impossible because they alone would cost more than h. Therefore i=j and i≥ceil((k+1)/2). For h≤m there is no such part. At h=m+1 this forces the single part h. Conversely that part fails: choose s=k−h and r=s+1≤h, so the block with d₁ on its right gains e_h and the prefix misses it. These two forbidden partitions are distinct since h≥2.

## Direct replay

```js
console.log((()=>{

const maxN=17;let checked=0;
function part(h){const a=Array(h+1).fill(0);a[0]=1;for(let i=1;i<=h;i++)for(let j=i;j<=h;j++)a[j]+=a[j-i];return a[h]}
for(let n=6;n<=maxN;n++){
 const sizes=Array.from({length:Math.floor(n/2)+1},()=>new Map());
 for(let mask=1<<(n-1);mask<1<<n;mask++){
  const S=[0];for(let i=0;i<2*n;i++)S.push(S.at(-1)+(mask>>(i%n)&1));
  const k=S[n];if(k<3||k>Math.floor(n/2))continue;
  const area=S.slice(1,n).reduce((a,b)=>a+b,0), h=area-k*(k-1)/2,m=Math.floor(k/2);
  if(h>m+1)continue;
  let ok=true;outer:for(let i=1;i<n;i++)for(let j=1;j<n;j++)if(S[i+j]<S[i]+S[j]){ok=false;break outer}
  if(ok)sizes[k].set(h,(sizes[k].get(h)??0)+1);
 }
 for(let k=3;k<sizes.length;k++){const l=n-k,m=Math.floor(k/2);for(let h=0;h<=m+1;h++){
  const want=part(h)-(h===m+1?1+Number(l<2*h):0);
  if((sizes[k].get(h)??0)!==want)throw Error(JSON.stringify({n,k,h,got:sizes[k].get(h),want}));checked++;
 }}
} return checked;
})());
```

This checks 170 size/density/layer combinations under the original prefix inequalities. It counts marked words at the low-area edge, not the actual Project 11 quotient.
