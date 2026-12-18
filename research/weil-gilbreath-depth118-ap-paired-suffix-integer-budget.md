# The depth-118 step-30 and step-210 tails split at the marked integer read

Compare the first admissible six-point placements in the [density–span frontier](https://github.com/eliottcassidy2000/math/blob/463c483aee9eda43a2d326a24d29ae4df96f4ee6/research/weil-gilbreath-depth118-append-density-span-frontier.md). Step 30 starts at shift 306, and step 210 at shift 152. Only the named old rightmost half-gap
```
G=332306998946228968225951765070086145
```
is needed to compute the first mixed right-hand driver. The earlier old tape is not recomputed. These are admissible offset placements, not actual prime continuations.

Write the six new half-gaps as (a,t,t,t,t,t), where a is half the positive start shift and t half the progression step. Let b_j be the rightmost entry of the half-gap absolute difference triangle in row j after the six appends. The entries through row 6 are exactly
```
b = (t,0,0,0,0,|a−t|, f^5(|G−a|)),     f(u)=|u−|a−t||.
```
Rows 0–4 see only the constant tail. Row 5 first sees a. At row 6 the new drivers that act on G along the left boundary of the mixed length-seven word are a followed by five copies of |a−t|. This is the [old giant-driver law](https://github.com/eliottcassidy2000/abstract-structures/blob/5e16f4724a8d3ba727fb048b377c9ee3fbeddac2/abstract-concepts/gilbreath-short-append-old-gap-retained-driver-obstruction.md), specialized before dropping the absolute values. For both placements G≥a+5|a−t|, so there are no sign changes at these gates.

| Step | a,t | row 5 | row 6 | integer slack b₀−b₆−2 |
|---:|---|---:|---|---|
| 30 | 153,15 | 138 | G−843 | 856−G |
| 210 | 76,105 | 29 | G−221 | 324−G |

The step-30 placement absorbs **622 more** of the old giant half-gap. Allowing for b₀, its row-six slack is still **532 higher**. In both cases the row-six driver and the row-six slack have the same respective parities. This is the first *mixed* suffix (including the old tape) and hence the first point at which this particular old-gap error budget can be compared. It is **not** claiming agreement of every parity read: row 5 has opposite parities. Indeed row 5 already fails b₀≥b₅+2 at step 30 but passes it at step 210. The two consecutive integer tests prefer different placements.

## Sharp threshold for just these two reads

For h≥2 new marks equally spaced after the first, write the half-gaps (a,t,…,t), t≥1. The necessary maximal-fragmentation tests considered here are b₀≥b_(h−1)+2 and b₀≥b_h+2. The first puts 2≤a≤2t−2. In that range the total absorption B=a+(h−1)|a−t| is at most (h+1)t−2h (maximize the convex expression at its endpoints). The exact nested absolute values always give b_h≥G−B, even if a chain crosses zero. Thus
```
G ≤ (h+2)t−2h−2.
```
Conversely if t meets this bound and G≥(h+1)t−2h, the choice a=2t−2 meets **both** of these tests exactly by the no-crossing computation. In particular, for the depth-118 G and h=6, the minimum t permitted by these two reads is 41538374868278621028243970633760770. If one also requires the necessary wheel condition 30|2t for a six-term integer progression, its minimum rounds up by 5. This does not assert that the chosen a satisfies the other wheel restrictions, any later deficit, or any primality requirement. The optimization is of these two named integer reads, not of an actual launch.

The [local-update/global-read atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/README.md) separates a local stencil from alternative states hidden by a read; the [physical-slot rule](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/phase-window-common-physical-witness.md) requires the same old gap and same state in the actual comparison; and the [residue register](https://github.com/eliottcassidy2000/math/blob/a65db81606d27a7db93c9db559bc5d60587ef3bd/research/gilbreath-launch-minimal-missing-residue-register.md) keeps admissibility separate from the integer driver. This is a synthetic inverse-launch obstruction, not a result about actual consecutive primes.

```js
const G=332306998946228968225951765070086145n;
const abs=x=>x<0n?-x:x;
function tail(a,t,h){
 let row=[G,a,...Array(h-1).fill(t)],b=[row.at(-1)];
 while(row.length>1){row=row.slice(1).map((x,i)=>abs(x-row[i]));b.push(row.at(-1));}
 return b;
}
const A=tail(153n,15n,6),B=tail(76n,105n,6);
if(A[5]!==138n||B[5]!==29n||A[6]!==G-843n||B[6]!==G-221n||
 (A[0]-A[6])-(B[0]-B[6])!==532n)throw Error("comparison");
const t=(G+14n+7n)/8n,C=tail(2n*t-2n,t,6);
if(C[5]>t-2n||C[6]>t-2n||8n*(t-1n)-14n>=G)throw Error("threshold");
```

## Exact agreement of the whole parity array

Use the next eligible start shift **210** on step 210 rather than the earliest shift 152. (The six offsets are 210,420,630,840,1050,1260; the [finite register](https://github.com/eliottcassidy2000/math/blob/463c483aee9eda43a2d326a24d29ae4df96f4ee6/research/weil-gilbreath-depth118-append-density-span-frontier.md) checks them.) Its half-gap tuple is (105,105,105,105,105,105). Both this tuple and the step-30 first placement consist of six odd values and use the identical old tape. Absolute difference reduces to XOR modulo two on the entire extended triangle, so **every parity report agrees**, not just at row six. The first mixed driver is now G−105 rather than G−843, a separation of 738; the corresponding integer slacks 208−G and 856−G differ by 648. The step-210 row-five driver is now zero. This pair has the exact same parity tape but strictly different integer budgets, and both still fail the row-six test.
