# Pinned Pascal triangles: exact distances at every even width

Extend the [width-seven pinned model](https://github.com/eliottcassidy2000/math/blob/dbb3f42957bfbc826dd3197d0f8a5d62990d3653/research/littlewood-gilbreath-pinned-steinhaus-bit-distance.md). If the outer half-gaps and total span are equal in two trusted parity/sign transcripts, their second-bit difference seed x has zero endpoints and even Hamming weight. Its entire difference is the [binary forward-difference triangle](https://github.com/eliottcassidy2000/math/blob/af1fe1052f27353205f7ebaf05f705775639586a/research/riemann-gilbreath-second-bit-distance-pascal-triangle.md). The minimum nonzero weight with these pins is exactly
```
2n−2                           if n≡0 mod 4, n≥4;
2n−4                           if n≡2 mod 4, n≥6;
n−1+floor(n/2)                 if n≡1 mod 4, n≥5.
```
Widths n≡3 mod 4 are not classified here. This proves a distance of the binary model, and hence a lower bound for any nonzero arithmetic discrepancy with these pins. It does not rule out zero-distance aliases or assert prime realizability of the extremizers.

## Four triangles at even width

Let n=2m. Split the top row into even and odd addresses E,O, each of length m, with E₀=O_(m−1)=0. Put S=E+O (length m) and T_i=O_i+E_(i+1) (length m−1), working over F₂. Because taking two differences is an XOR at distance two, the four subtriangles by row and column parity have top rows E,O,S,T. Their weights add exactly. S has even Hamming weight.

Recall that at width m≥4 the minimum is m (all ones or an endpoint singleton), and the next weight is b(m)=m−1+floor(m/2). If all four triangles are nonzero, their weight is at least 4m−1. For any improvement one of the following cases is necessary.

1. **E=0 or O=0.** The other width-m word appears twice and is not minimal, since it has even weight and one endpoint zero. The width-(m−1) word is that same word truncated at its forced zero endpoint. Its weight is ≥m−1, and ≥m when m is even: at odd width m−1 all three minima have odd seed weight. This gives ≥4m−2 for even m and ≥4m−4 for odd m.
2. **S=0.** Then E=O=A has two zero endpoints, and T is the first difference of A. A is not a minimum word. T has even seed weight by telescoping the endpoints, so the same bounds apply.
3. **T=0.** Then O is E shifted left, padded by zero. Neither E nor O is all ones, and S is nonzero. If both E and O are nonminimum, the sum is ≥2b(m)+m, sufficient at both parities. If one is a minimum singleton, the three nonzero seeds, up to reversal and swapping the first two, are an endpoint singleton, its next-to-boundary neighbor, and their sum. Their triangle weights are m, m−1+floor(m/2), and m+floor((m−1)/2), respectively. For the middle formula, a singleton one position from the boundary has a permanent interior trace until the final row, plus the alternating boundary contribution. For the last formula, deleting the two-bit top row leaves a next-to-boundary singleton in a width-(m−1) triangle. The sum is 4m−2.

When m is even an adjacent pair one cell in from the boundary is the last construction and attains 4m−2. When m is odd, choose E=O to be the alternating word beginning and ending in zero, so T is all ones. This gives precisely 4m−4. The small widths four and six follow by direct enumeration (or by summing the same four subtriangles directly).

## Width 1 modulo 4

No minimum triangle has two zero endpoints, so the second-weight bound applies. The alternating seed 0101...010 has zero endpoints and even weight at width 1 modulo 4, and realizes that bound. This is why the pinned distance can drop when the width increases by one, even though the allowed fault budget grows in the unconstrained triangle.

## Replay through width twenty

```js
function W(a,n){let t=0;for(let i=n;i;i--){for(let q=a;q;q&=q-1)t++;a=(a^(a>>1))&((1<<(i-1))-1)}return t;}
for(let n=4;n<=20;n++){
 let min=Infinity;
 for(let a=2;a<1<<(n-1);a+=2){
  let c=0;for(let q=a;q;q&=q-1)c++;if(c%2===0)min=Math.min(min,W(a,n));
 }
 let goal=[2*n-2,n-1+Math.floor(n/2),2*n-4,null][n%4];
 if(goal!==null&&min!==goal)throw Error([n,min,goal]);
 console.log(n,min);
}
```
