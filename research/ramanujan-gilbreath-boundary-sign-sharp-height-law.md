# Exact weak and strict tape heights for any lone left-boundary sign

In a positive integer source tape of length P, measure signs by right parent minus left before taking absolute values. Prescribe one negative at the left boundary at depth h, with 2<=h<=P−1. Write k=P−h for its distance from the tip (including its row). If all other comparisons are nonnegative, the least possible peak is

**W(P,k) = 1 + C(P−2,k) + C(P−2,k−2).**

If all other comparisons are strictly positive, the least peak is

**S(P,k) = 2^(P−1) + C(P−2,k) − C(P−2,k−1).**

Use zero for binomial coefficients outside their range. At the midpoint this recovers the [two midpoint height formulas](https://github.com/eliottcassidy2000/math/blob/1b53400faaa84e1b27ed2293c8e97fdba24bdb17/research/gilbreath-midpoint-negative-height-catalan-barrier.md). At k=2 it recovers the [penultimate weak peak](https://github.com/eliottcassidy2000/math/blob/785a6163cc521d43c54b8f8b97125930cda573e5/research/ramanujan-gilbreath-penultimate-sign-two-parity-blocks.md).

## Proof

Above the marked comparison, all comparisons have the positive orientation. Row h starts at a positive value, so its pointwise least allowable sequence is y_i=1 weakly. Strictly its initial forward differences of every order are at least 1; the binomial expansion gives y_i>=2^i, attained by y_i=2^i. For k=1 this just says y_0>=1.

Invert to row h−1 by anchoring the second entry b, not the first: the predecessor is (b+y_0,b,b+y_1,b+y_1+y_2,...). Then all entries increase independently with b and each y_i. Thus its coordinatewise least form is z_i=i−1+2[i=0] in the weak case (b=0), or z_i=2^i−1+2[i=0] strictly (b=1). This uses h>=2 so that row h−1 need not itself be a strictly positive source row. Below, invert by ordinary prefix sums T, choosing the smallest admissible initial constants: 0 except source constant 1 in the weak case; all 1 in the strict case. These monotone inverses minimize every coordinate and make the last source coordinate the peak.

Put n=P−1 and r=h−1. The prefix operator sends C(i,j) to C(i,j+1), and T^r[i=0](n)=C(n−1,r−1). In the weak case the peak is 1+C(n,r+1)−C(n,r)+2C(n−1,r−1). In the strict case T^r2^i(n)=2^n−sum_{j=0}^{r−1}C(n,j). The sum cancels the strict row constants; the peak is 2^n−C(n,r)+2C(n−1,r−1). Pascal's identity gives the formulas.

## Least weak peak among full-rank left-boundary signs

For dyadic P>=8, the sign at h=P−4 gives [full frozen mod-eight rank](https://github.com/eliottcassidy2000/math/blob/d215f5b608d2ef9e995eace83d4153fb1f316459/research/fermat-gilbreath-four-from-tip-single-sign-sharp-four-source-repair.md). No boundary sign earlier than P/2 is full-rank and none at h=P−1,P−2,P−3 is full-rank, by the [early and power-of-two-distance obstructions](https://github.com/eliottcassidy2000/math/blob/b147535abec22462daf8a9d9764228c21a3bdedc/research/littlewood-gilbreath-single-negative-rank-placement-census.md), where the distance variable is k−1. Thus all competitors have 4<=k<=P/2. W is strictly increasing there: both binomials increase weakly until k=P/2−1 and the lower one increases strictly. At the final step, writing m=P/2−1, the difference is C(2m,m)(2m−2)/((m+1)(m+2))>0. Hence the least weak peak among all full-rank left-boundary placements is **1+C(P−2,4)+C(P−2,2)**, attained at h=P−4. At widths 8,16,32,64 it is 31,1093,27841,559737.

This optimizes only *left-boundary* signs and ties-allowed integer realization. The frozen rank reflects to the right boundary, but in the same right-minus-left convention its physical cost need not reflect. The [right-boundary minimum](https://github.com/eliottcassidy2000/math/blob/0dd6df1d12d432062f058a2147b9519dd3f74e97/research/gilbreath-weak-height-global-single-sign-quadratic.md) is quadratic, not quartic. Strict realization still has exponential peak there, and local congruences are an additional cost. No prime occurrence or anchored Gilbreath conclusion follows.

## Exact replay (Node.js)

```js
const C=(n,k)=>{let x=1n;if(k<0||k>n)return 0n;for(let j=1;j<=k;j++)x=x*BigInt(n-j+1)/BigInt(j);return x};
for(let P=4;P<=64;P++)for(let h=2;h<P;h++)for(const strict of [false,true]){
 const k=P-h;
 let a=Array.from({length:k+1},(_,i)=>(strict?2n**BigInt(i):BigInt(i))-1n+(i===0?2n:0n));
 while(a.length<P){let m=(strict||a.length===P-1)?1n:0n;a=[m,...a.map(v=>m+=v)];}
 const W=strict?2n**BigInt(P-1)+C(P-2,k)-C(P-2,k-1):1n+C(P-2,k)+C(P-2,k-2);
 if(a.at(-1)!==W)throw Error("peak");
 for(let u=1;u<P;u++)a=a.slice(1).map((v,i)=>{const y=v-a[i];
   if((y<0n)!==(u===h&&i===0)||strict&&y===0n)throw Error("sign");return y<0n?-y:y;
 });
}
```
