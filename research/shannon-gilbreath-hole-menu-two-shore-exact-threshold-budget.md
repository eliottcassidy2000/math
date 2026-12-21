# Exact two-shore optimization of one-sided hole middles

Extend [Weil's exact three-port difference test](https://github.com/eliottcassidy2000/math/blob/273891ccbbf492fded61f356ff63dcfc3b119b73/research/weil-gilbreath-one-sided-hole-exact-three-port-difference-test.md) and [Parmenides's nonadjacent hole families](https://github.com/eliottcassidy2000/abstract-structures/blob/ee276d627d856745266ece7b8ce50bf305b88986/abstract-concepts/gilbreath-one-sided-holes-named-port-budget.md).

Let A=[0,D] minus nonempty H⊆[1,t], D≥3t. The endpoints 0,D are forced, and all remaining obligations have one short length h∈H and one long length D−k, k∈H. A useful third or later middle must lie on a shore (long distance D−k is at least D−t). For 1≤u≤t:

* high middle D−u covers every short row and the columns C_u={k∈H:k−u∈A};
* low middle u∈A covers rows L_u={h∈H:u+h∈A or u−h∈A}, with columns k≥u.

Let c(X) be minimum number of high sets C_u covering X. Let l(k) be minimum number of low row sets L_u with u≤k covering all H (infinity if impossible). Then the exact total middle count is

```
2 + min( c(H), min_{k∈H} [c(H∩[1,k−1]) + l(k)] ).
```

Proof: if high middles alone cover H, pay c(H). Otherwise take the least column k not covered by them. All earlier columns must be high-covered. Every short row at this k must be covered by a low middle with u≤k, and all these same lows remain available in every later column. This proves the lower bound and construction. In the converse construction it causes no harm if the selected high middles also cover k. Thus a two-dimensional H×H test reduces to two one-dimensional set-cover recurrences linked by a single threshold. It is not necessary to guess full low-high rectangles.

## Reflection transfer: a bounded high-only price

If a mixed optimal solution uses h high and s>0 low middles at threshold k, let U be the largest low offset. There is an all-high solution with at most 2h+s non-endpoint states. Keep the h original high shifts, include their translates U+a, and include U and all positive differences U−v for other low offsets v. To see coverage for x≥k, set y=x−U≥0. If y is not a hole then U covers x. If y is a hole below k, its original high shift a has y−a∈A, so U+a covers x. If y is a hole at or above k, then y≥k≥U≥v for every low v. Its low-row coverage forces y+v∈A (the alternative v−y is negative, except impossible equality since v survives and y is a hole). Thus v≠U and U−v covers x. Offsets exceeding t are unused and can be dropped. This gives a factor less than two for s>0 without assuming low-only dominance. If the original high bank is empty the transfer costs at most s.

## First necessary mixed-shore schedules

For every t≤8 high-only attains the minimum over all hole sets. At t=9 exactly three menus require a mix to attain their optimum:
```
{1,3,6,7,8,9}
{2,4,6,7,8,9}
{3,4,6,7,8,9}
```
Each costs four actual middles total instead of five restricted to the two endpoints and high middles. For the first menu the optimal bank is {0,D,D−1,5}, where high offset 1 handles columns 1,3,6 and low 5 covers all short rows for k≥5. The high-only optimum uses shifts 1,4,7; shift 1 is forced by the first hole, and no single shift can cover all three remaining 7,8,9. This holds for every D≥27. The result is structurally analogous to a seam that can be repaired on two shores more cheaply than one.

Exhaustive census t=9,…,13 of menus where mixed beats all-high: 3,8,16,45,93 respectively. The max saving in each census is one; no all-t one-saving claim. The recurrence is independently simpler than direct H×H cover and agrees on the first failing t.

## Replay (exact subsets; no prime-gap claims)
```js
function solve(t,h){let H=[];for(let i=1;i<=t;i++)if(h>>(i-1)&1)H.push(i);let m=H.length,all=(1<<m)-1,ok=x=>x>=0&&(x>t||x===0||!(h>>(x-1)&1)),C=[],L=[];
for(let u=1;u<=t;u++){let c=0,l=0;for(let i=0;i<m;i++){let k=H[i];if(ok(k-u))c|=1<<i;if(ok(u+k)||ok(u-k))l|=1<<i}C.push(c);L.push(ok(u)?l:0)}
let hm=new Int8Array(1<<m).fill(127);hm[0]=0;for(let s=0;s<=all;s++)if(hm[s]<127)for(let u=0;u<t;u++){let z=s|C[u];hm[z]=Math.min(hm[z],hm[s]+1)}
let hi=hm[all];for(let s=all;s>=0;s--)for(let b=1;b<=all;b<<=1)if(!(s&b))hm[s]=Math.min(hm[s],hm[s|b]);
let lm=new Int8Array(1<<m).fill(127);lm[0]=0;let best=hi,where=null;for(let u=1,i=0;u<=t;u++){let l=L[u-1];if(l)for(let s=0;s<=all;s++)if(lm[s]<127){let z=s|l;lm[z]=Math.min(lm[z],lm[s]+1)}
if(H[i]===u){let q=hm[(1<<i)-1]+lm[all];if(q<best){best=q;where=u}i++}}
return {H,hi,best,where}}
let results=[];for(let t=1;t<=13;t++){let max=0,ex=null,counts=0;for(let h=1;h<1<<t;h++){let q=solve(t,h);if(q.hi>q.best)counts++;if(q.hi-q.best>max){max=q.hi-q.best;ex=q}}results.push({t,max,counts,ex})}console.log(results)
```

## Archive connections
* The [Zeckendorf nonadjacent hole bank](https://github.com/eliottcassidy2000/abstract-structures/blob/ee276d627d856745266ece7b8ce50bf305b88986/abstract-concepts/gilbreath-one-sided-holes-named-port-budget.md) is the special one-extra-offset case, not the full space. The recurrence separates the least unfilled column from the entire hole shape.
* [Fermat's minimum live-port basis](https://github.com/eliottcassidy2000/math/blob/753294bb30f9403920e07bcf200b3750b28df3c2/research/fermat-gilbreath-minimum-live-port-basis-at-language-cuts.md) is a general hitting-set; here the nested columns make its two-dimensional incidence separable.
* The [projective tetrahedral pair repairs](https://github.com/eliottcassidy2000/math/blob/a36a4700bc2e54371448179ecd726b44f93f90e3/05-knowledge/results/fermat_tetrahedral_pair_repairs_projective_weighting_20261211.md) and the [Recamán inverse-pair symmetry seam](https://github.com/eliottcassidy2000/math/blob/main/research/euclid-recaman-normalizer-one-pair-cube-seam.md) show why changing which shore stores the marked state changes actual cost while retaining the target observation. Here the transfer bound is exact in direction and independent of D.

All these are formal positive-menu languages after an additive translation, not actual consecutive-prime gaps or a proof of Gilbreath.
