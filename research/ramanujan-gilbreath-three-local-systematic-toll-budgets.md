# Three-local toll checks: the tetrahedron and the cost of named reads

In the [five-million certificate](https://github.com/eliottcassidy2000/math/blob/75de9cb35e02255a76257af47e48761fa2683f4f/research/gilbreath-five-bit-six-reads-through-five-million.md) the seven extra flags certify exactly when five compulsory flags and at least one of two alternative flags are on. [Weil's read model](https://github.com/eliottcassidy2000/math/blob/f90ce1b946d75d4cef34d0bc7eae1f2c9484e7f2/research/weil-gilbreath-six-toll-bank-binary-read-fault-budgets.md) distinguishes the actual all-on state from every bad state. The six-coordinate subspace identifying the alternative differences consists of the zero state and bad states. On this subspace fixed queries must produce a binary code of minimum distance three for one error and four for one error plus one erasure. Conversely, a code on six named flags works by discarding one alternative. Contraction cannot increase query fan-in. Here a systematic bank includes the six individual reads after contraction.

## Sharp finite budgets

**One error, fan-in three: ten checks, even systematically.** Put the six flags on the edges of a tetrahedron, read each edge by itself, and use the four vertex stars as parity queries. A single changed edge has two parity hits, and two distinct changed edges have distinct endpoint patterns, so it has distance three. The radius-one sphere bound rules out nine. In contrast, systematic fan-in two needs twelve, because each flag must occur in at least two added checks, and six cyclic adjacent pairs attain this bound. The nonsystematic fan-in-two optimum is eleven, as in Weil's proof.

**One error plus one erasure, fan-in three: eleven checks unrestricted, twelve systematic.** For eleven, use query-support masks (least significant bit is the first flag)
```
33,5,14,32,38,19,21,17,28,13,42
```
These have weight at most three. The 63 nonzero input differences have output-weight histogram {4:26, 6:24, 8:13}; the replay below checks all of them. The unrestricted lower bound follows by puncturing any length-ten distance-four code to a length-nine distance-three code and using the same sphere bound, 64(1+9)>2^9. For a systematic bank each flag needs three added incidences, so at least six added triples are required. Take the six cyclic triples of consecutive coordinates on a six-cycle. Each column has odd weight three, and the six columns are distinct. A one-bit change hits three parities, a two-bit change at least two (distinct, equal parity), and a three-bit change at least one (odd parity). Higher input weight already suffices.

## General fixed systematic one-error criterion

For m data flags, r added checks of fan-in at most k are feasible exactly when there are at least m distinct subsets of size at least two of [r] and the **sum of the m smallest such sizes**, counting the binomial multiplicities, is at most rk. The syndrome column for a flag is its support among the added checks. Distance three holds precisely if all such columns have weight at least two and are distinct, the parity-check criterion in [Hamming's original construction, pp. 150–151](https://doi.org/10.1002/j.1538-7305.1950.tb00463.x).

For sufficiency take all smaller layers and part of the last layer. Complete layers give constant row degree. Choose the partial layer to minimize the sum of squared row degrees. If degrees of i,j differ by at least two, the layer contains more sets containing i but not j than the reverse; swapping i for j in one of the former must give an unused set. That swap strictly decreases squared degree. Thus the support family can have maximum row degree equal to the ceiling of its average. This is the exact fan-in test, not just the sphere bound. When m fits the weight-two layer the entire construction is a nearly regular simple graph; for six flags and four added checks it is literally K4.

## What transfers

The [four-vertex contact atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-four-tournament-xor-contact.md) already distinguishes named XOR contacts from integer-height data. Here the tetrahedron is an incidence code, not a theorem about tournament orientation, primes, or an ascent budget along a physical edge. The [dyadic edge obstruction](https://github.com/eliottcassidy2000/math/blob/646de6cffa1efb3b6191d9b80cc608b85eb7618b/research/gilbreath-dyadic-edge-ascent-parity-read-lower-bound.md) concerns the different task of deciding the edge budget from raw traces. A useful next test is to impose both defects on that problem: ask for a sharp adaptive fault budget for a named dyadic edge, rather than assuming the fixed toll encoding also prices its computation.

## Replay

```js
const wt = n => {let s=0; for(;n;n&=n-1)s++; return s};
for(const [rows,d] of [
 [[33,5,14,32,38,19,21,17,28,13,42],4],
 [[1,2,4,8,16,32,7,14,28,56,49,35],4],
 [[1,2,4,8,16,32,7,25,42,52],3]
]){
  if(rows.some(q=>wt(q)>3)) throw Error("fan-in");
  const hist={};
  for(let x=1;x<64;x++){
    const v=rows.reduce((n,q)=>n+wt(x&q)%2,0);
    hist[v]=(hist[v]||0)+1;
  }
  if(Math.min(...Object.keys(hist).map(Number))!==d)throw Error(JSON.stringify(hist));
  if(rows.length===11 && JSON.stringify(hist)!=='{"4":26,"6":24,"8":13}') throw Error("histogram");
}
```
