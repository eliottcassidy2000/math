# The Rule 218 triple delay for every two-pulse seed

The [nearest-opposite-parity seam](https://github.com/eliottcassidy2000/math/blob/0958ed43dcb8373b8a8347f6c8fe849f9be16b94/research/hadamard-rule90-210-first-parity-contact.md) locates the first Rule 210 difference for any finite input. Rule 218 toggles only 111 relative to Rule 90. Here is the exact comparison for two pulses with arbitrary separation.

Even separation never separates 218 from 90. For pulses at 0 and 2d+1, the first 111 in Rule 90 occurs at the smallest odd t strictly greater than d. Hence **Rule 218 first differs at t+1=d+2+(d mod 2)**. In comparison 210 first differs at d+1; the delay is exactly 1 or 2.

Proof. In row t, each pulse occupies its own parity rail, at offsets −t+2j from its start for j a submask of t (Lucas, or expansion of the binary factors). A 111 requires overlapping rails and two neighboring indices on one rail, hence t>d and t odd: an even t has no two consecutive submasks. For d even take t=d+1 and left-rail indices d,d+1; the middle bit is index 0 in the right rail. For d odd take t=d+2 and left-rail indices d+1,d+2; the middle bit is index 1 in the right rail. In each case the selected indices are submasks of t. Reflection reverses the pulses and yields the companion triple. The named site, not just the lag, is given by the same marked parity formula.

The result is for benign finite public pulses. Arbitrary mixed supports can cancel, and this calculation does not prove anything about stationary-center Rule 30.

```js
for(let d=0;d<=512;d++){
 let x=(1n<<BigInt(d+4))|(1n<<BigInt(3*d+5)), t=0;
 for(;!(x&(x>>1n)&(x>>2n));t++)x=(x<<1n)^(x>>1n);
 if(t!==d+1+d%2)throw Error(d);
}
```
