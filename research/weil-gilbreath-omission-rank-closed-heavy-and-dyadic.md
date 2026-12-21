# Closed omission-parity ranks in the heavy and dyadic regimes

Use the [fixed-order coefficient path](https://github.com/eliottcassidy2000/math/blob/7388a9ae3c01f0b00f861115708ae0b982a49a0c/research/heraclitus-gilbreath-fixed-order-omission-coefficient-rank-path.md), with N+1 normalized point parities and m interior omission flags. Write S=N−m. The rank of the collection of all order-m coefficient forms has these closed cases:
```
m >= S                rank = S − (m mod 2)
m < S, S a power of 2  rank = 2 floor(m/2) + 1
m = 1                 rank = 2^popcount(S) − 2 + [S even]
```
The last case covers every S, not just powers of two.

## Path intervals and overlap

By the exact path basis, a binary submask s of S supplies all enabled edge indices i in
`[max(s,ceil((s+m)/2),1), min(s+m−1,floor((s+S+m−2)/2),N−2)]`.
Take the union across s, then add one to its size only if the base coefficient C0 has odd sum on some enabled component. This converts the [transposed Pascal selector](https://github.com/eliottcassidy2000/math/blob/477f258eafd85c4ea0170b9d96a792a446da41e2/research/cauchy-gilbreath-omission-parity-transposed-pascal-theorem.md) into a staircase of ordinary intervals rather than an enumerated read bank.

For m>=S>=2 the interval simplifies to `[ceil((m+s)/2),floor((m+S+s−2)/2)]`. For consecutive submasks s<s', the next interval starts no later than one past the previous end whenever s'−s<=S−1: equivalently `ceil((m+s')/2)<=floor((m+S+s)/2)`. When S is not a power of two, every consecutive submask gap is at most S−1. Therefore the interval union is contiguous and has S−(m mod 2) edges. The base C0 has all support in the corresponding connected component. Indeed its support is among i=1,...,m, and there the condition is that 2i−m be a submask of S+1. All these indices fit the component. Their number is even: for even S, use submasks of the odd integer S+1 with a prescribed parity (at least one other bit is freely chosen), and for odd S, every submask of S+1 is even (either all or none qualify). Thus there is no extra dimension.

For even S a power of two the only intervals are from 0 and S. If m>=S is even they meet with no missing edge, and the same base parity argument applies. If m>=S is odd they leave exactly one missing edge: the two base marks `ceil(m/2)` and `ceil(m/2)+S/2` lie on opposite sides. The extra base vector restores one dimension, leaving S−1. At S=1 there are no enabled edges; the base is nonzero exactly when m is even.

For even S a power of two and m<S, the two end intervals are separated and each has floor(m/2) edges. The two base marks are `ceil(m/2)` and S, in opposite components (possibly isolated). Thus the extra base vector contributes one dimension.

Finally for m=1 edge i is enabled precisely when i is a proper positive submask of S. If S is even then the base has a 1 at isolated vertex 1; if S is odd then the base is the sum of edges indexed by nonzero even submasks of S, pairing each with its adjacent odd submask. This gives the last formula.

The extra base dimension is the rank correction for a disconnected marked interface, as in the [rooted local versus global test](https://github.com/eliottcassidy2000/abstract-structures/blob/fef195b2f099a2e749e2ec1b402404bb7f896ea9/concepts/marked-path-jet-comparison/gilbreath-three-gap-full-guard-width-frontier.md), not a new integer-overflow test. Closing the parity basis does not recover the even-magnitude information in the [delayed double omission at 73](https://github.com/eliottcassidy2000/math/blob/7f9192d25a6520aa675fb6e0e98008a5a55939bc/research/weil-gilbreath-two-omissions-delayed-failure-53.md).

```js
const f=(N,m)=>{const S=N-m,E=[],C=[];for(let i=1;i<N-1;i++){let lo=Math.max(0,i-m+1,2*i+2-N),hi=Math.min(S,i,2*i-m);let z=0;for(let b=2**Math.floor(Math.log2(S));b>=1;b/=2)if((S&b)&&z+b<=hi)z+=b;if(hi>=lo&&z>=lo)E.push(i);}
for(let i=0;i<=N;i++){const a=i-Math.max(0,m-i),b=N-i-Math.max(0,Math.min(m,i-1));if(a>=0&&b>=0&&!(a&b))C.push(i);}
let odd=0,s=0;for(let i=0;i<=N;i++){s^=+C.includes(i);if(!E.includes(i)){odd|=s;s=0;}}return [E.length,odd,E,C];};
let count=0;
for(let S=1;S<=160;S++)for(let m=1;m<=2*S+2;m++){
 if(m<S&&(S&(S-1)))continue;
 const [e,d]=f(S+m,m),want=m>=S?S-(m&1):2*Math.floor(m/2)+1;
 if(e+d!==want)throw Error(JSON.stringify({S,m,e,d,want}));
 count++;
}
for(let S=1;S<=1024;S++){
 const [e,d]=f(S+1,1), pc=S.toString(2).replaceAll("0","").length;
 if(e+d!==2**pc-2+Number(S%2===0))throw Error(String(S));
}
console.log(count,1024);
```
