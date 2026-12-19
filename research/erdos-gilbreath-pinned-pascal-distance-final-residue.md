# The last pinned Pascal residue: width 3 modulo 4

Let a binary word of length n have zero endpoints and even Hamming weight, and let W be the number of ones in its entire forward-XOR triangle. For n≡3 mod 4, the minimum nonzero W is

    18 at n=11,
    2n−2 at n=7 and at every n≡3 mod 4 with n≥15.

For n≥23 in this class there are exactly two extremizers: a consecutive pair of ones one site in from either boundary. This completes the [pinned-distance formula in the other three residue classes](https://github.com/eliottcassidy2000/math/blob/d48d98c1d2db1ac9af344d4e53bc7df5cbfb6be2/research/riemann-gilbreath-pinned-pascal-distance-all-even-widths.md). It concerns the binary mask under trusted parity and comparison signs, not whether the optimal mask is realized by prime half-gaps. Zero-distance aliases are not excluded.

## Odd-width splitting

Write n=2m+1, with m odd. Let E and O be the even and odd address subsequences, of lengths m+1 and m. Write S_i=E_i+O_i and T_i=O_i+E_(i+1) for 0≤i<m, over F₂. Two forward differences are a distance-two XOR, so the four triangles, split by parity of depth and starting address, have top rows E,O,S,T. In particular

    W(x)=W(E)+W(O)+W(S)+W(T).

Both E endpoints are zero, and both S and T have even Hamming weight by the pins. Use the [unrestricted minimum and second weight](https://github.com/eliottcassidy2000/math/blob/af1fe1052f27353205f7ebaf05f705639586a/research/riemann-gilbreath-second-bit-distance-pascal-triangle.md), j and b(j)=j−1+floor(j/2). At odd j, all three minimum seeds have odd weight. Thus nonzero S and T each contribute at least b(m), and nonzero E contributes at least b(m+1) since its endpoints are zero. The following estimates cover m≥9.

- **All four nonzero.** The total is at least b(m+1)+m+2b(m)=(11m−5)/2>4m.
- **E=0.** The other three are the same nonzero even-weight O. Their total is at least 3b(m)=(9m−9)/2, which is ≥4m at m≥9 and strict above nine.
- **O=0.** Then E itself has two zero endpoints and even weight at width m+1≡0 mod 4, so it contributes at least 2m by the even-width pinned theorem. Both truncations are nonzero and even-weight. The total is at least 2m+2b(m)=5m−3>4m.
- **S=0 or T=0.** Both cannot vanish for a nonzero x: that would make E constant with zero endpoints. By reversal assume S=0. Then O is E with its last zero deleted and T is the first difference of E. If O is not a minimum seed, the total is at least b(m+1)+2b(m)=(9m−5)/2>4m. If O is minimum, its first site is zero, so it must be the last singleton. E is then a singleton one site in from the boundary. Its triangle has weight (3m+1)/2 (one permanent trace and the alternating boundary trace); T contributes one less than E. Together with W(O)=m the total is 4m, realized by the stated adjacent pair.

This also classifies equality once m>9. Width 19 has a third extremizer: the seed with addresses 3,7,11,15 marked (zero-based). Width 11 is exceptional because E=0 and O=01010 give three copies of a weight-six triangle, below the adjacent-pair cost of 20.

## Exact small-width replay

```js
function W(a,n){
 let t=0;
 for(let i=n;i;i--){
  for(let q=a;q;q&=q-1)t++;
  a=(a^(a>>1))&((1<<(i-1))-1);
 }
 return t;
}
for(const [n,goal,count] of [[7,12,7],[11,18,1],[15,28,2],[19,36,3],[23,44,2]]){
 let min=Infinity,ways=0;
 for(let a=2;a<1<<(n-1);a+=2){
  let p=0;for(let q=a;q;q&=q-1)p^=1;
  if(p)continue;
  const w=W(a,n);
  if(w<min){min=w;ways=0;}
  if(w===min)ways++;
 }
 if(min!==goal||ways!==count)throw Error([n,min,ways]);
 console.log(n,min,ways);
}
```

The exceptional width is a consequence of the pins and address split, not an improvement in known bounds for Gilbreath's prime-2 wall.
