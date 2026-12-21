# One extra even step removes the first-crossing height spikes

Use [the exact Beatty maximum for the first contracting prefix](./collatz-first-coefficient-crossing-exact-beatty-maximal-correction.md). Suppose a shortcut word has its first contraction at t with o odd operations, and the *next* operation is even too. Let P=3^o and C be the prefix correction. Then after t+1 steps
```
T^(t+1)(x) = (P*x+C)/2^(t+1),   2^(t+1)−P>P.
```
The correction is unchanged. A positive seed that still has not dropped must satisfy
```
x ≤ C/(2^(t+1)−P) < C/P ≤ o/3.
```
Using the exact Beatty maximum improves the final uniform bound asymptotically to o/(6 ln 2)+o(o). Thus the enormous height spikes caused by a first denominator near zero disappear with one additional even step. This is a conditional descent certificate, not a claim that the next bit is always even. The two child subcylinders of a fixed prefix are distinguished by exactly that next parity bit.

For the same range through 20,000 odds, the maximum of the exact integer height fence in this even extension is **4,777**, at o=19,897 and t+1=31,537. This is the largest algebraically possible *upper fence* in that range, not an attained seed. It replaces the first-crossing-only ceiling 206,178,386 in this one-bit subclass.

More generally, with k≥1 consecutive even steps after the crossing a non-descender satisfies x<C/P /(2^k−1)≤o/(3(2^k−1)). In particular if o≤3(2^k−1), no positive seed can still be above its starting height.

## Replay
```js
let P=1n,C=0n,best=-1n,where=[];
for(let o=1;o<=20000;o++){
 C=3n*C+(1n<<BigInt(P.toString(2).length-1));P*=3n;
 let t=P.toString(2).length+1,D=(1n<<BigInt(t))-P,H=C/D;
 if(H>best){best=H;where=[o,t];}
}
if(best!==4777n||where.join()!=="19897,31537")throw Error("height fence");
```
