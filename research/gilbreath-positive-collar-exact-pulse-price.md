# Exact pulse price behind the dyadic reset collar

For the [positive delay construction](https://github.com/eliottcassidy2000/math/blob/bdd047677680ccf1f35c33ecd000af2d8e2bc35d/research/gilbreath-positive-tail-all-cap-sharp-reset-then-reheat-deadline.md), keep the collar 2^(r−1),…,1 and pad with 1. Put a scaled pulse X≥1 at position t≥r (zero-based). For this particular collar and padding, the smallest pulse that reheats the merged wall at tap t+1 is exactly
```
3 + #{j : 0≤j≤r−2, j & (t−r)=0}.
```
The price ranges from 4 to r+2 and depends only on t−r modulo the least power of two ≥r−1. At every delay for which the lower binary digits of t−r are all one through that modulus, pulse 4 suffices. This is an exact price within the given construction, not a global lower bound over all positive capped tapes.

For the baseline, write c_i(q) for column i at depth r−1−i+q, for 0≤i≤r−1. Along q=0 every value is one; above this diagonal in depth all values are binary. At i=r−1 every q>0 is zero because the top suffix is constant. Thus for i≤r−2 and q≥1, c_i(q)=c_i(q−1) XOR c_(i+1)(q). It follows by Pascal induction that c_i(q)=binom(q+r−2−i,r−2−i) mod 2. A first connection to the [first-turn kernel](https://github.com/eliottcassidy2000/math/blob/da1746111fdf65659b9ef683b8d210bde0ade93e/research/gilbreath-cap-three-first-turn-pascal-kernel.md) is that the time-shifted diagonal, rather than the total number of siblings, is the relevant Pascal coordinate.

The exceptional pulse moves along its right edge; each baseline sibling to its left is at depth t−1−i in column i. For i>r−1 these siblings are all zero except for i=t−1, at which depth zero gives one. If t=r, that first sibling is i=r−1 instead, and already contributes one. For i=r−1 with t>r, the baseline contributes zero. The remaining siblings are precisely c_i(t−r) for 0≤i≤r−2. Lucas tells us that the number of unit siblings is 1+P, where P is the count in the formula. The pulse composed with a unit sibling decreases by one until reaching zero, after which unit/zero siblings keep it in {0,1}; zero siblings change nothing. Hence the final driver exceeds one iff X≥3+P, and the reheated wall equals 1+2(X−2−P). The earlier taps are unchanged. This computes a price for synthetic tapes, not the prime-gap wall.

```js
let count=0;
for(let r=2;r<=7;r++)for(let t=r;t<=r+63;t++)for(let X=1;X<=r+2;X++){
 let row=Array.from({length:t+1},(_,j)=>j<r?2**(r-1-j):j===t?X:1);
 let w=0;for(let i=0;i<=t;i++){if(i===r)w=0;if(i>=r){const g=row[0];w=w>=g?w-g:g-w-1;if(i<t&&w)throw Error('early');}row=row.slice(1).map((x,j)=>Math.abs(row[j]-x));}
 let P=0;for(let j=0;j<=r-2;j++)P+=((j&(t-r))===0);
 if((w>0)!==(X>=3+P))throw Error(JSON.stringify({r,t,X,w,P}));
 if(w>0&&w!==X-2-P)throw Error('height');
 count++;
}
if(count!==2496)throw Error(String(count));
```
