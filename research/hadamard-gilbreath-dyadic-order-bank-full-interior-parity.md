# A logarithmic order bank recovers the full interior omission parity

This uses [the interval description of the fixed-order path basis](https://github.com/eliottcassidy2000/math/blob/f5c75235f55828ab017247e6130168a46b745a14/research/weil-gilbreath-omission-rank-closed-heavy-and-dyadic.md), not a bound for integer Gilbreath heights.

**Claim.** For any N+1 points with N>=4 and with both endpoints retained, a bank of at most floor(log2 N)+2 positive omission orders spans exactly the full N−2 dimensional space of relative parity on the N−1 interior points. In particular neither endpoint parity nor an overall interior flip can be recovered from these coefficients. There is a choice of N−2 independent coefficient reports from the bank; the explicit edge-by-edge method uses at most 2(N−2).

For each order m let S=N−m. A submask s of S gives adjacent edge i exactly when it lies in the interval
`max(0,i−m+1,2i+2−N) <= s <= min(S,i,2i−m)`.
The edge itself is obtained by XORing two coefficient reports whose named omission sets differ by one adjacent swap.

Let L=floor((N−2)/2). For i<=L choose s=0. The condition is then simply ceil(m/2)<=i<=m−1. Orders 2,4,8,... up to L+1 give adjoining strips, and order L+1 covers the remaining edge indices up to L. Reversing the tape covers the other end. For odd N=2d+1 (d>=2), the only remaining edge is i=d. Choose m=d if d is even, or m=d+1 otherwise. In both cases S is odd, so s=1 is a submask and passes the two inequalities. This completes the whole adjacent path: its N−2 edges are independent and recover all relative interior parity.

For the upper rank bound, each positive-order coefficient vanishes on either isolated endpoint: the transposed weight has a negative index there, since the endpoint is fixed and every omission lies strictly to one side. Each individual retained tape has at least two points, so its mod-two difference of positive order annihilates the all-ones input. Combining these statements, each report has even support entirely in the interior. Thus its span cannot exceed the edge span already constructed. For N=3, m=1 alone gives the single interior edge as its base coefficient.

The graph dictionary is literal: mixing scales joins disconnected components into the ordinary path of named comparisons. It cannot recover an even excess, as illustrated by the [fifth-order omission at 113](https://github.com/eliottcassidy2000/math/blob/bca7421e01eb63ad630baf2c0005219c31a4fa86/research/hadamard-gilbreath-pure-fifth-order-five-clean-appends.md). That requires a separate integer threshold check.

```js
function bank(N){
 const L=Math.floor((N-2)/2), M=[];
 for(let m=2; m-1<=L; m*=2)M.push(m);
 if(L>0)M.push(L+1);
 if(N%2===1){const d=(N-1)/2;M.push(d%2===0?d:d+1)}
 return [...new Set(M.filter(m=>m<N))];
}
function check(N,m,i){const S=N-m;let lo=Math.max(0,i-m+1,2*i+2-N),hi=Math.min(S,i,2*i-m);if(lo>hi)return false;
let s=0;for(let b=2**Math.floor(Math.log2(S));b>=1;b/=2)if((S&b)&&s+b<=hi)s+=b;
return s>=lo;}
for(let N=4;N<=2048;N++)for(let i=1;i<=N-2;i++)if(!bank(N).some(m=>check(N,m,i)))throw Error(N+","+i);
```
