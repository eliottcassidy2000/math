# Common backward words force a sharp absolute span on Collatz join cubes

The [common-backward-word theorem](https://github.com/eliottcassidy2000/math/blob/bd9b9fb96fa57c457e785c0269d78fe109d36597/research/collatz-join-cubes-shared-backward-word-exact-budget.md) minimizes the total forward halvings. The same parameters minimize a different quantity: the **absolute distance between the smallest and largest starting odd sites** of the cube. This allows a direct comparison with a finite band width.

For r independent disjoint adjacent swaps on either signed rail, and any prescribed common J-step backward exponent word, put i_j=2j−1, d_j=2·3^(i_j+J), and P_j=Σ_{k<j}(d_k+2). The exact smallest span over the common-terminal constructions is

    Σ_{j=1}^r 2^P_j [2^(d_j+1)−2] / 3^(i_j+1).

The terms are integers. In particular for a four-start cube sharing one backward step, the two unavoidable independent increments at the minimizing parameters are 58,254 and `2^20(2^163−2)/81`. This is already larger than 3^69, the first-band width ceiling for [all 447 listed Banthia periods](https://github.com/eliottcassidy2000/math/blob/77620f366456995418f293ae616bf219ba478200/research/collatz-one-cut-dyadic-itinerary-population-budget.md). An eight-start cube with no common backward mark prescribed also exceeds 3^69. So neither pattern fits inside such a first band, even when no constraint is put on the intermediate heights. This does not prohibit a cube outside that band, and the four starts of a genuine merge cannot all be distinct sites of a single primitive cycle anyway.

## Why minimizing the halving budget also minimizes the span

At an adjacent switch starting at odd position i, let a<b be its two exponents and P the total halvings strictly before the pair. Swapping changes the initial odd start by the signed value whose magnitude is `2^P(2^b−2^a)/3^(i+1)`. Keeping the common specified backward word forces 3^J to divide each start difference. The order of 2 modulo 3^(i+1+J) therefore gives b−a≥2·3^(i+J), with equality attainable as in the source theorem.

Because the swaps occupy disjoint pairs and their pair totals are fixed, these increments add independently. The two extreme vertices choose independently the smaller and larger contribution of each pair; the span is exactly the sum of the absolute increments, regardless of sign. With a≥1 the jth magnitude is bounded below by `2^P · (2^(1+2·3^(i+J))−2)/3^(i+1)`. The factor after 2^P strictly increases with i: writing U=2^(2·3^(i+J)), its ratio at i+1 to i is (U²+U+1)/3>1. Also P is at least the sum of the preceding r-pair minima and i≥2j−1. Thus each individual term is minimized by the same packed placement. The common-terminal construction realizes that placement with the prescribed predecessor residue and arbitrary sufficiently large translation. It attains the span but supplies no positive lower bound on *ratio* of the starting heights when their absolute scale is unconstrained.

```javascript
function minSpan(r,J) {
 let P=0n,S=0n,W=[]
 for(let j=1n;j<=BigInt(r);j++){
  const i=2n*j-1n, d=2n*3n**(i+BigInt(J));
  const v=2n**P*(2n**(d+1n)-2n)/3n**(i+1n);
  if(v*3n**(i+1n)!==2n**P*(2n**(d+1n)-2n))throw Error('integrality');
  W.push(v);S+=v;P+=d+2n
 }
 return [P,S,W]
}
const a=minSpan(2,1),b=minSpan(3,0),cap=3n**69n;
if(a[0]!==184n||a[1]<=cap||b[1]<=cap||minSpan(2,0)[1]>=cap)throw Error('collar')
return JSON.parse(JSON.stringify({fourShared:a,fourFree:minSpan(2,0),eightFree:b,cap},(_,x)=>typeof x==='bigint'?x.toString():x))
```
