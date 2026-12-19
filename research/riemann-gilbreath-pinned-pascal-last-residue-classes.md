# The last pinned Pascal widths: 11 is the sole 3-mod-4 exception

In the [endpoint-and-span-pinned binary triangle problem](https://github.com/eliottcassidy2000/math/blob/d48d98c1d2db1ac9af344d4e53bc7df5cbfb6be2/research/riemann-gilbreath-pinned-pascal-distance-all-even-widths.md), the nonzero top row must have zero endpoints and even weight. The remaining case is n≡3 mod 4, n≥7. Its minimum is **2n−2** except at **n=11, where it is 18**. Width three has no nonzero pinned seed. Together with the earlier residue classes, this classifies every width. The arithmetic caveat is unchanged: these are binary triangle distances, not assertions that prime windows attain them.

Write n=2m+1 with m odd. Split into the length-(m+1) even top row E, the length-m odd top row O, and the two length-m first-step half rows
```
R = E[0:m] + O,     T = E[1:m+1] + O.
```
Again the four triangular weights add. E has zero endpoints; the common parity of E and O forces both R and T to have even seed weight. For odd width m≥5, an even-weight nonzero seed is never a minimum, so either of those rows, if nonzero, contributes ≥b=(3m−3)/2 by the [second-weight theorem](https://github.com/eliottcassidy2000/math/blob/af1fe1052f27353205f7ebaf05f705775639586a/research/riemann-gilbreath-second-bit-distance-pascal-triangle.md).

It suffices to prove the result for m≥9; the remaining widths 7, 11 and 15 are checked below.

- If all four subtriangles are nonzero, their total is ≥(m+1)+m+2b=5m−2≥4m.
- If E=0, the other word O is repeated three times and has even seed weight, giving ≥3b≥4m.
- If O=0, E is nonzero with pinned endpoints and even weight. Its width m+1 is divisible by four, so it contributes ≥2m by the even-width result. Both R and T are truncations at zero endpoints and hence are nonzero; add ≥2b to get at least 4m.
- If R=0 or T=0, O is E with one zero endpoint removed. The other of R,T is the first difference of E. E is not a width-(m+1) minimum, so it contributes ≥(3m+1)/2. If O is also nonminimum, it and the remaining half row contribute ≥2b, giving ≥(9m−5)/2≥4m. Otherwise O is a singleton at the only endpoint not forced zero (it cannot be all ones). E is a next-to-boundary singleton, and its difference is an adjacent boundary pair. Their three weights are exactly (3m+1)/2, m, (3m−1)/2, totaling 4m.

The latter case is realized for every m by putting the two ones at the first two interior sites of the original top row, the seed 01100...0. For n=11 the exceptional seed uses E=0 and O=01010: its three nonzero copies each have weight six, for a total of 18.

## Small cases replay

```js
const pop=a=>{let t=0;for(;a;a&=a-1)t++;return t};
function W(a,n){let t=0;for(let i=n;i;i--){t+=pop(a);a=(a^(a>>1))&((1<<(i-1))-1)}return t;}
for(const [n,expected] of [[7,12],[11,18],[15,28]]){
 let low=Infinity;
 for(let x=2;x<1<<(n-1);x+=2)if(pop(x)%2===0)low=Math.min(low,W(x,n));
 if(low!==expected)throw Error([n,low,expected]);console.log(n,low);
}
```
