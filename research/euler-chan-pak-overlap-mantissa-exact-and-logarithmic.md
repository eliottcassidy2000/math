# One strong count needs only a logarithmic mantissa

Build on the [all-scale two-public-vertex decoder](https://github.com/eliottcassidy2000/math/blob/main/research/chan-pak-all-scale-two-public-vertex-overlap-decoder-padic-lattice-bridge.md), and improve the [fixed truncation through 65 gates](https://github.com/eliottcassidy2000/math/blob/419c9cdfba69f77e97a0360b55c726588c4c0254/research/euler-chan-pak-one-strong-probe-separated-intervals-through65.md). Retain the bit length L of the count H and its first b bits, padding the short case if needed. This is a normalized leading-bit read. Unlike a fixed cutoff measured from zero, it prices every histogram at its own magnitude.

## Exact finite precision

| Numerical types | Gates | Histograms | Exact smallest uniform leading b, given L | Maximum L |
|--:|--:|--:|--:|--:|
| 5 | 5 | 126 | 11 | 43 |
| 5 | 10 | 1001 | 13 | 86 |
| 5 | 20 | 10626 | 17 | 172 |
| 5 | 40 | 135751 | 20 | 343 |
| 5 | 65 | 864501 | 21 | 557 |
| 6 | 5 | 252 | 13 | 43 |
| 6 | 10 | 3003 | 18 | 86 |
| 6 | 20 | 53130 | 22 | 172 |
| 6 | 35 | 658008 | 27 | 300 |

Thus for 65 three-party gates, **21 leading bits plus the length** suffice, not the fixed-cutoff upper bound of 59 leading positions previously given. For 35 four-party gates the sharp normalized budget is 27 bits plus length. These sharp results are for binary prefixes (not arbitrary rounding grids, adaptive digits, or protocols for actually computing the prefix).

To verify minimality, sort exact H by numerical length, then lexicographically within the length. Prefix classes are contiguous, so the worst collision occurs between adjacent strings in one length class. The longest common prefix plus one is exactly the least sufficient uniform b.

```js
const H=[[37,29,17,33,23],[27,37,29,33,37,33]],
      F=[[376,320,224,360,272],[288,352,320,336,376,360]];
for(let k=0;k<2;k++)for(const m of (k?[5,10,20,35]:[5,10,20,40,65])){
 const p=a=>a.map(x=>Array.from({length:m+1},(_,j)=>BigInt(x)**BigInt(j)));
 const h=p(H[k]),f=p(F[k]),A=[];
 function go(i,n,x,y){
  if(i===h.length-1){A.push((x*f[i][n]+y*h[i][n]).toString(2));return;}
  for(let j=0;j<=n;j++)go(i+1,n-j,x*f[i][j],y*h[i][j]);
 }
 go(0,m,1n,1n);
 A.sort((a,b)=>a.length-b.length||(a<b?-1:a>b?1:0));
 let best=0;
 for(let j=1;j<A.length;j++)if(A[j].length===A[j-1].length){
  let i=0;while(i<A[j].length&&A[j][i]===A[j-1][i])i++;
  if(i===A[j].length)throw Error("collision");
  best=Math.max(best,i+1);
 }
 console.log(k,m,A.length,best,A.at(-1).length);
}
```

## All scales: O(log(m+1)) retained bits

The linked proof's real-logarithm ingredient supplies a polynomial *relative* gap between any two distinct cover products. More explicitly for f>f', the fixed rational-base logarithm bound gives f/f'−1≥c m^(−K), with constants depending only on the list of gate types. For sufficiently large m, c m^(−K)≤1 and h/f≤(37/224)^m is less than c m^(−K)/2. Hence for the actual counts H=f+h and H'=f'+h',

    (H−H')/H' ≥ (c m^(−K)−(37/224)^m)/(1+(37/224)^m) ≥ (c/3)m^(−K).

This uses only fixed-base linear forms in logarithms, not any discrete-log computation for the compression result. Two positive integers with equal binary length and b-bit prefix differ relatively by less than 2^(1−b). Thus O(log(m+1)) leading bits suffice eventually; the all-scale injectivity theorem allows one constant large enough to cover the finitely many remaining m by retaining their exact counts. The length also costs O(log(m+1)) bits to transmit, since every count has O(m) bits.

Conversely the histogram domain has binom(m+t−1,t−1) elements for t numerical types, so Θ(log(m+1)) total report bits are necessary by simple counting. The mantissa-plus-length read is order-optimal with only two public wrapper vertices. This is a bound on the information in a report once the count is computed, not on the communication required to produce it or on Chan–Pak coverage.
