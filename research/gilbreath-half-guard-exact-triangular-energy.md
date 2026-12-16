# Exact triangular energy of the half-unit Gilbreath guard

This strengthens the [half-unit guard certificate](https://github.com/eliottcassidy2000/math/blob/a8eb19d233ab7b53a7991ded7e00064c6bd4a4c9/research/gilbreath-single-fractional-guard-mass-decoder.md) from a zero test to a sharp quantitative identity for any odd positive wall word. No assertion about the sizes of the prime wall entries is needed or made.

Write w_t=1+2b_t and doubled guard g_t=1+2e_t, with e_0=0. The guard recurrence gives e_(t+1)=max(2b_t−e_t,e_t−2b_t−1). For T(k)=k(k+1)/2, the two branches have the same potential because T(k)=T(−k−1). Expanding yields
```
e_t + T(e_(t+1)) − T(e_t) = b_t(2b_t+1) − 2b_t e_t.
```
So the pooled mass excess S_N=∑_(t=1)^N e_t satisfies the exact identity
```
S_N + e_N(e_N−1)/2 + 2∑_(t=0)^(N−1) b_t e_t
    = ∑_(t=0)^(N−1) b_t(2b_t+1).
```
The cross term is precisely the cancellation when a new wall fault arrives before the guard has reset. Each term on the left is nonnegative. Since e_t+e_(t+1)≥2b_t in both branches, the total true wall excess B=∑ b_t gives
```
B + e_N/2 ≤ S_N ≤ ∑ b_t(2b_t+1) ≤ B(2B+1).
```
The lower bound S_N=B is attained on an even-length constant wall word: the guard alternates between excesses 2b and 0. The upper bound is attained by one fault b₀=B followed by at least 2B−1 safe inputs: the guard excesses count down from 2B to 1. These are sharpness examples for odd wall words, not assertions of prime realizability. If every future wall value is 1, the still uncollected excess is exactly e_N(e_N−1)/2. The recurrence also gives e_t≤2 max_(j<t)b_j. None of these identities bounds the prime faults in advance.

```js
const T=x=>x*(x+1)/2;
let count=0;
for(let b=0;b<=200;b++)for(let e=0;e<=200;e++){
 const h=(Math.abs(1+2*e-2*(1+2*b))-1)/2;
 if(h!==Math.max(2*b-e,e-2*b-1)||e+T(h)-T(e)!==b*(2*b+1)-2*b*e||e+h<2*b)throw Error([b,e]);
 count++;
}
if(count!==40401)throw Error(count);
```
