# Six is the fixed-moment capacity threshold for cubic-scale Pollock banks

A bank here fixes the index sum S and square sum Q, with k positive centered indices 2≤x_i≤U. Its output is the sum of F(x_i)=(x_i³−x_i)/6. Let D_k(U) be the largest number of different outputs in a single bank. Then for every fixed k≥3,
```
D_k(U) = U^(min(k−3,3)+o(1)).
```
The same exponent holds if all indices must be distinct, and for octahedra or cubes. This is a theorem about *cardinality*, not gaps or interval coverage. It complements the [six-slot finite gap banks](https://github.com/eliottcassidy2000/math/blob/158a53c0c453d46a1062818ce62121a4e53fd43a/research/pollock-six-slot-fiber-ladders-and-crt-marked-scale.md), the [three-slot angular ladder](https://github.com/eliottcassidy2000/math/blob/66084d4f71fcc883ad01a0ead6b2772b02ec3017/research/littlewood-pollock-growing-angular-three-slot-ladder.md), and the [fifteen-slot interval theorem](https://github.com/eliottcassidy2000/math/blob/a4c3fd9c152112257ed02be3d865a452be3e9e1c/research/pollock-fifteen-slot-fixed-moment-cubic-interval.md). The last gives literal intervals with an optimal-order index cap; the present upper bound says at least six slots would be necessary at that scale.

**Upper bound, from the angular bank's hexagonal norm.** Fix the first k−3 indices. The remaining a,b,c have specified sum s and square sum q. Set u=a−b, v=b−c, so u²+uv+v²=(3q−s²)/2. The triple is uniquely recovered from u,v,s whenever the inverse is integral. If the norm is zero there is at most one triple; otherwise unique factorization in the Eisenstein integers bounds the number of norm representations by O_ε(U^ε), since the norm is O_k(U²). Indeed for each split prime power p^e in the norm there are at most e+1 exponent choices for one conjugate prime, inert and ramified factors have at most one choice, and there are six units. This gives O(U^(k−3+ε)) ordered tuples per bank, uniformly in S,Q. The output range is independently O_k(U³).

**Lower bound, from cubic collision energy.** Take all ordered distinct tuples in [2,U]^k, numbering ≫_k U^k. By [Wooley's cubic mean value theorem](https://arxiv.org/abs/1401.3150), the energy for equality of the first three power sums is O_(k,ε)(U^ε(U^k+U^(2k−6))). Cauchy–Schwarz therefore gives ≫ U^(min(k,6)−ε) distinct triples of first, second and third power sums. There are O_k(U³) possible pairs (S,Q). Some bank thus has ≫ U^(min(k−3,3)−ε) distinct third power sums, each a different tetrahedral total. For the same tuples, the cube output is the third power sum and the octahedral output is (2 sum x_i³+S)/3, equivalently four times the tetrahedral output plus S, as in the [octahedral transfer](https://github.com/eliottcassidy2000/math/blob/b87ab47cd7d60f2bf981c47ff8a560e7fa8b2df9/research/hardy-pollock-sparse-radix-628-and-octahedral-transfer.md). These changes preserve cardinality, not the consecutive gap pattern.

**Consequences.** For any fixed δ>0, at least ≫_(k,δ) U^(3−δ) different moment pairs have ≥U^(min(k−3,3)−δ) outputs for sufficiently large U: run the preceding lower bound on all triples with ε<δ/2, discard the contribution of the small banks, then use the uniform upper bound with ε<δ/2 on each large bank. Five slots in one bank cannot give an interval of length L at U=O(L^(1/3)); they would need U≥L^(1/2−o(1)). Even a union of B five-slot banks at that cap needs B≥L^(1/3−o(1)). For an individual sparse digit chain of m outputs, width W and maximum gap g, its effective radix 1+W/g≤m, so the universal bound applies regardless of the gap algorithm. It does not contradict subpolynomial but unbounded radix on three slots, nor does the six-slot lower bound assert anything like a short maximum gap. This is the distinction between the [marked local/global Pollock card](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/pollock-local-vs-global), the lattice capacity, and actual interval coverage.

## Ordered prime-gap test of the same two numbers

For the physical half-gap tape, the two symmetric moments forget a different thing: order-dependent Rule 90 parity. Here are two runs of **actual consecutive primes**, with the same sum 16, square sum 68, and with both end gaps fixed:
```
107,109,113,127,131,137,139     → (1,2,7,2,3,1)
2081,2083,2087,2089,2099,2111,2113 → (1,2,1,5,6,1)
```
The depth-five absolute-difference apex has opposite parity: the binomial stencil mod 2 reads positions 0,1,4,5. The two multisets are themselves different, so this is not just a reversal or a permutation. Earlier [Gilbreath moment work](https://github.com/eliottcassidy2000/math/blob/main/research/weil-gilbreath-width-seven-moments-and-parity-widths.md) records signed comparisons and moments of cumulative positions; this witness uses moments of the **gap heights**, without the sign transcript. It rules out those two moments plus the end gaps as a universal readout of interior-apex parity on actual primes. It does not bound uniform runs or concern the leading Gilbreath column.

```js
const prime = n => {
  if (n < 2) return false;
  for (let d=2; d*d<=n; ++d) if (n%d===0) return false;
  return true;
};
for (const p of [107,2081]) {
  const a=[];
  for (let n=p; a.length<7; ++n) if (prime(n)) a.push(n);
  const v=a.slice(1).map((x,i)=>(x-a[i])/2);
  let row=v;
  while (row.length>1) row=row.slice(1).map((x,i)=>Math.abs(x-row[i]));
  console.log(a,v,v.reduce((s,x)=>s+x,0),v.reduce((s,x)=>s+x*x,0),row[0]);
}
```
