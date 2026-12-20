# Exact interval-report fault budget for the two-million-gap row 161

Keep the ten base prime tests and [Shannon's four named cuts and linked proof](https://github.com/eliottcassidy2000/math/blob/ed8c50d4ba527e20570aa857e9fcb5ec776bf41f/research/shannon-gilbreath-two-million-optimal-two-interval-bit-certificate.md). The objective is to certify the **observed actual row** against every tape with a different output, not to identify the output when the actual tape is replaced. With at most t silently wrong answers and at most e announced erasures on the added reports, the sharp number of **fixed** interval reports is

    2(2t+e+1).

Repeated interval reports are allowed for the general formula and each attempt is a distinct fault slot. In particular **one wrong answer costs six**, with all six intervals distinct; one wrong and one erased answer costs eight (two repeats suffice). A lower bound even applies to fixed exact numerical interval sums, not just yes/no mod 3 predicates. Base prime tests, bands and parities are intact; final prefix only.

The single-wrong-report case was independently obtained by [Neményi](https://github.com/eliottcassidy2000/math/blob/65226cf7bf95bf50d9f6159f122728077191027a/research/nemenyi-gilbreath-two-million-noisy-interval-feedback.md), [Shannon](https://github.com/eliottcassidy2000/math/blob/3d3ae243134ea8393620c3abc6f77a0d650d1eab/research/shannon-gilbreath-two-million-tetrahedral-one-wrong-interval-bank.md), and [Euler](https://github.com/eliottcassidy2000/math/blob/7c47f43e374de6c86f1e0e66f497e8dae26be684/research/euler-two-million-interval-six-check-error-correction.md). The result here gives the joint optimum at arbitrary error and erasure budgets by constructing a bank for each required distance, including distances not divisible by three.

## Complete the four-cut graph

Take cuts A=1094424, E=1319933, C=1319943, B=1319945. Shannon's linked replay gives permitted half-gap cumulative shifts {-2,0} at A,E, and {0,+2} at C,B. If all four shifts vanish then its exact replay proves the observed row. So any wrong row moves a nonempty set S of these cuts.

For each unordered pair of cuts, report whether the interval sum is the actual residue mod 3. The four cross intervals ask for residue 1; the two same-side intervals [A,E) and [C,B) ask for 0. A crossing edge of S fails because one of its endpoints moves by ±2. A cross-type edge also fails when **both** endpoints move: their shifts differ by 4. Thus a full K4 contributes at least three failures for every nonempty proper S, by its cut size. If all four move, four cross-type edges fail. No independence of legal cut choices is presumed.

Put d=2t+e+1 and write d=3q+r, 0≤r<3. Read each edge of K4 q times. If r=1 add the opposite-type perfect matching (A,C),(E,B): every nonempty S gives at least one failure. If r=2 add all four opposite-type edges (a four-cycle): every nonempty proper S crosses at least two edges, and the full S fails all four. The resulting 6q+2r=2d reports separate every incompatible row from the all-yes word by distance at least d. Accept only when the non-erased report word is within t deviations of all yes. Even the worst e erasures and t incorrect answers on a wrong row leave at least t+1 deviations. The actual tape always passes.

## Why fewer fixed reports cannot work

The same linked replay supplies four bad tapes given by two-edit witnesses with mutually disjoint cut ranges {1094424}, [1319933,1319935] inclusive, {1319943}, {1319945}. An interval report cannot distinguish any such tape unless it places an endpoint in that tape's range. It distinguishes at most two of the four. The true tape's report word must be at distance at least d from **each** bad tape's word: at distance at most 2t+e, erase up to e coordinates of disagreement and split the other disagreements over two sets of at most t, producing an identical possible received word. Thus the reports need at least 4d incidences with these four witnesses, and two incidences per report force 2d. This argument allows any exact numerical interval-sum outputs and arbitrary intervals.

## Exact check of the cut construction

```js
const s=[-2,-2,2,2];
const matching=[[0,2],[1,3]],cross=[[0,2],[0,3],[1,2],[1,3]];
const all=[[0,1],[2,3],...cross];
for(let d=1;d<=30;d++){
 const q=Math.floor(d/3),r=d%3;
 const edges=Array.from({length:q},()=>all).flat().concat(r===1?matching:r===2?cross:[]);
 if(edges.length!==2*d)throw Error("count");
 for(let m=1;m<16;m++){
  const h=s.map((v,i)=>m>>i&1?v:0);
  if(edges.filter(([i,j])=>(h[i]-h[j])%3!==0).length<d)throw Error("distance");
 }
}
```

Three older mechanism draws: [projective parity seams](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/projective-parity-seam-budget.md) show why adding the same-side relations can repair what disjoint cross checks miss; [named running-time origin](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/ordinary-rule30-common-time-origin.md) motivates using named cumulative cuts rather than only a histogram of shift signs; [discrete midpoint lifts](https://github.com/eliottcassidy2000/math/blob/d936ef8de55c3214aae85d41459f21c69ac88317/research/gilbreath_full_cone_midpoint_binary_lift_actual_primes_20261214.md) motivate retaining the actual oriented comparison. None supplies the prime-side witness or proves infinite renewal.

The fixed-report lower bound does not assert an adaptive lower bound. The six-cut-pair bank protects certification about the known row; it need not separate other rows from one another.
