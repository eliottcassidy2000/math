# Pinned Steinhaus distance at widths three modulo four

This completes the binary endpoint-and-span-pinned distance after [the even widths and widths 1 mod 4](./riemann-gilbreath-pinned-pascal-distance-all-even-widths.md). For n≡3 mod 4 and n≥7, the exact distance is **2n−2**, except that at **n=11 it is 18**. At n=3 the shortened code has no nonzero word. As in the [width-seven prime example](./littlewood-gilbreath-pinned-steinhaus-bit-distance.md), these are distances of *nonzero* next-bit discrepancies under a common sign log, not assertions that every binary word lifts to actual consecutive primes.

## Proof by the four parity pieces

Write n=2m+1 with m odd. The even sites give E of length m+1 with both endpoints zero, and odd sites give O of length m. Work over F2. The two intermediate words of length m are S_i=E_i+O_i and T_i=O_i+E_(i+1). At even difference depths, the two parity subtriangles are driven by E and O; at odd difference depths, by S and T. Hence the weight is the sum of the four Steinhaus weights.

Use the [minimum and second-weight formula](./riemann-gilbreath-second-bit-distance-pascal-triangle.md): the only weight-n words at n≥4 are the endpoint singletons and all ones; the next possible weight is b(n)=n−1+floor(n/2). For m≥5, a nonzero E has weight at least b(m+1)=(3m+1)/2, and a nonzero length-m word of even seed weight has triangle weight at least b(m)=(3m−3)/2.

- If none of the four words vanish, the total is at least b(m+1)+3m>4m.
- If O vanishes, S and T are truncations of E by a zero, hence both nonzero and even. The total is at least b(m+1)+2b(m)=(9m−5)/2≥4m.
- If E vanishes, O=S=T is even and the total is at least 3b(m)≥4m for m≥9. For m=5 and 7, the minimum triangle weights among nonzero even seeds are respectively 6 and 10 by the small replay below. For m=5 the word O=01010 gives 18, the exceptional distance.
- If S vanishes, O is E with the final zero removed, and T is the first difference of E. Therefore T is even because both endpoints of E are zero. Both are nonzero. If O is not a minimum seed, the total is again ≥b(m+1)+2b(m)≥4m. Otherwise O is the final singleton, since its first entry is zero. E is then the next-to-final singleton, and T has adjacent ones at its final two entries. Their respective weights are m, b(m+1), and m+floor((m−1)/2), which sum to 4m. The last formula follows by removing T's top row, leaving a next-to-boundary singleton at width m−1. The case T=0 is the reversal of S=0.

Thus 4m=2n−2 is both lower bound and attained whenever m≥7; the same S=0 construction gives a candidate of weight 4m when m=5, but 18 is smaller. Direct replay checks m=3. The 18-weight example at n=11 has two bits in positions 3 and 7 (zero-based); it is not a boundary disturbance. For all other widths three modulo four, two adjacent interior bits directly beside an endpoint suffice to attain 2n−2.

```js
const pop=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
function W(x,n){
  let w=0;
  for(;n;n--){w+=pop(x);x=(x^(x>>1))&((1<<(n-1))-1);}
  return w;
}
for(const [m,w] of [[5,6],[7,10]]){
  let best=Infinity;
  for(let x=1;x<1<<m;x++)if(pop(x)%2===0)best=Math.min(best,W(x,m));
  if(best!==w)throw Error("small even seed");
}
for(let n=7;n<=19;n+=4){
  let best=Infinity;
  for(let x=2;x<1<<(n-1);x+=2)if(pop(x)%2===0)best=Math.min(best,W(x,n));
  if(best!==(n===11?18:2*n-2))throw Error("pinned distance");
}
```
