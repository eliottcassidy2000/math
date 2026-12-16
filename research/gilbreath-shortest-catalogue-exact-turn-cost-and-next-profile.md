# Exact costs of prescribed Gilbreath turns on the last mixed catalogue

At d+1 labels, the [minimum mixed-profile catalogue](https://github.com/eliottcassidy2000/math/blob/f1e18ca68e3520c9781e4140bc5b9e2b97e45c25/research/gilbreath-minimum-diameter-mixed-d-plus-one-catalogue.md) has just the top turn and span 2^d+d−3. For d≥4 the least span **among other mixed direction words** is
```
                   2^d − 1 + 3d(d−3)/2.
```
It is attained only by a single turn one row below the top turn, up to reversing the direction word (reflecting the catalogue). This is a gap between profiles, not the second smallest span among all catalogues realizing the same optimal profile.

More generally, if the one required turn is at integration from a sorted row of length m to length m+1, with 2≤m≤d−1, its exact excess over the all-up span 2^d−1 is
```
E_m(d) = sum(i=1..m−1) binom(d−1−i, d−m−1)
                         · (2^m + 1 − 2^i − 2^(m−i)).
```
A requirement that the *first* turn occur there has the same minimum: extra turns only increase the span. For fixed m this exact excess is a polynomial in d of degree m−1, with leading coefficient (2^(m−1)−1)/(m−1)!.

## Integrate a lone turn

At the smallest endpoint of each absolute difference row put 1. For each integration, choose ascending prefix sums of the upper row if the comparison direction is unchanged, or descending prefix sums if it changes. This is the minimal positive integer triangle for its prescribed word, since every other such triangle has every endpoint at least 1 and nondecreasing entries with respect to the upper-row values. Ascending integration minimizes each sorted output entry; either integration is monotone in the sorted input, and propagates any increase strictly in the final sum.

With no turn the length-m row is (1,2,…,2^(m−1)). Its descending integration gives excess 2^m+1−2^i−2^(m−i) at index i, zero at the two endpoints. Each subsequent ascending integration is strict-prefix summation of the excess vector. After L=d−m−1 such steps the coefficient of entry i in the final sum is binom(d−1−i,L). This proves the formula and the polynomial statement.

## The cheapest different word

If a word has any turn at m≥3, removing its other turns can only lower the span, strictly if there was another turn. Thus it suffices to minimize E_m(d) over m≥3. The value at m=3 is 3[binom(d−2,2)+(d−3)]=3d(d−3)/2.

* If 4≤m≤d−3, the i=1 summand alone is at least 7 binom(d−2,2), strictly above E_3(d). Here binom(d−2,m−1)≥binom(d−2,2).
* If m=d−2≥4, the same summand is (d−2)(2^(d−3)−1). It is 28>27 at d=6 and strictly above E_3(d) for d≥7, where 2^(d−3)−1≥2d.
* If m=d−1≥4, all m−1 interior entries of the immediate turn are at least 2^(m−1)−1. This gives at least (d−2)(2^(d−2)−1)>E_3(d) for d≥5.

Hence the cheapest distinct word has only m=3 flipped. At depth four the best mixed span is 17 and the next profile costs 21; at depth five the two spans are 34 and 46. The result is on synthetic integer catalogues, not on which subsets of a prime shift catalogue are selected.

```js
function c(n,k){if(k<0||k>n)return 0n;let b=1n;for(let j=1;j<=k;j++)b=b*BigInt(n-j+1)/BigInt(j);return b;}
function E(d,m){let S=0n;for(let i=1;i<m;i++)S+=c(d-1-i,d-m-1)*((1n<<BigInt(m))+1n-(1n<<BigInt(i))-(1n<<BigInt(m-i)));return S;}
for(let d=4;d<=100;d++){
 if(E(d,2)!==BigInt(d-2)||E(d,3)!==BigInt(3*d*(d-3)/2))throw Error("formula");
 for(let m=4;m<d;m++)if(E(d,m)<=E(d,3))throw Error("minimum");
}
```
