# Exactly two shape / parity / lone-sign types occur at the four-hole nonic onset

At width **2²²=4,194,304**, degree-nine cancellation in the four-hole minimum-sign frozen model is not confined to (1,16384). A second exact witness has gap shape **(1,32768)**, first hole **524289**, and **163,838 distinct reversed pairs**. Its four lone partners have signs −,−,+,+ in ascending order. Together with the [known even (1,16384) witness](https://github.com/eliottcassidy2000/math/blob/be348a57eb43b5e26ac2ff9fc7783aa925ab4f72/research/gilbreath-four-hole-nonic-exact-onset-4194304.md), these are **exactly the two realizable types** at the onset width. This classifies types, not every possible placement or subset, and does not concern prime-gap realization.

## Exhaustion of the other types

Continue the six-coordinate [nonic lattice and weighted-Gram replay](https://github.com/eliottcassidy2000/math/blob/f8f6c0eb9c41ee7df2bddd36e7e152e6e8b4146c/research/littlewood-gilbreath-four-hole-nonic-exclusion-through-2097152.md) to b=524288 pair slots. Fix `v.res.map(BigInt)` to `v.map(BigInt)` in the pinned code so the certificate reads the array emitted by `scan`. All translations of each parity are covered by multiplication by the integer Newton unit. The filter order is exactly as in that replay.

Of **2,028,427** charts, **75** have an integral required jet. The histogram by first failed coordinate (columns 0 through 5) and successful jet (last column) is
`[0,551752,1304250,114376,57634,340,75]`.
Of the 75, only 28 have counts between zero and b. Of those, only two leave any placements after all required tests (joint rank, ordinary higher-moment inequalities, the unweighted Gram determinant, and the j- and (b−1−j)-weighted Gram determinants):

| Gaps, first-hole parity, lone signs | All placements | Rank/first/second | Higher | Ordinary Gram | j Gram | right-edge Gram |
|---|---:|---:|---:|---:|---:|---:|
| (1,16384), even, none | 516096 | 516096 | 467585 | 419583 | 419043 | 417994 |
| (1,32768), odd, −−++ | 507903 | 390703 | 376405 | 362105 | 313174 | 264243 |

Replay addition after the definitions only:

```js
const t=scan(524288);
const c=cert(524288,t.hits);
if(String(t.hist)!=="0,551752,1304250,114376,57634,340,75"||
 c.filter(r=>r.N[0]).length!==28)throw Error("screen tally");
const w=c.filter(r=>r.N[5]);
if(w.length!==2||
 String(w[0].N)!=="516096,516096,467585,419583,419043,417994"||
 String(w[1].N)!=="507903,390703,376405,362105,313174,264243"||
 String(w.map(r=>[r.x,r.z,r.a]))!=="1,16384,0,1,32768,1"||
 String(w[1].l)!=="0,-1,3,-1,32768,1,32771,1")throw Error("survivors");
```

## A verified witness for the second type

Use Hadamard's pinned six-moment construction above, retaining the full direct Taylor test. Replace only its last `const v=close(...)` and assertion block with:

```js
const types=test(1,32768,1);
const j=types.findIndex(a=>a[0]===12);
const v=close(262144,j,1,1,32768,32n,[18,17,17,15,16],0);
if(v?.flips!==163838||v.repairs!==6430||v.reserved!==33752||
   String(v.selectedFix)!=="8,1,7,1,9,1,6,1,10,1,5,1,11,1"||
   v.pre.join()!=="0,1120,23797137,-595263433656,-266024734504654006,-40316205141646230437840")
 throw Error("second nonic type");
console.log(v);
```

The even slot parameter h=262144 and odd parity give first hole 2h+1. Sign mask 12 encodes the two negative and two positive lone signs. This calls the existing distinct-index checks and directly tests all eight coefficients of the quotient by its fixed double zero, verifying degrees zero through nine in the original probe. The two exact witnesses are of different shapes and parities; the many translations of the first type do not imply the second.
