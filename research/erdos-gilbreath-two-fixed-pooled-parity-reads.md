# Two fixed parity reports recognize the span-free cap-ten frontier

**FINITE-EXACT.** In [Hadamard's span-free problem](hadamard-gilbreath-spanfree-two-adaptive-four-fixed.md), keep all 43 third-row reports, the wheel through 19, no independent span oracle, and one possible bad report in total. Hadamard shows that four single-address extras are needed if they are fixed, or two if they are adaptive. If a report may pool two named raw checks, **two fixed binary extras** suffice and are sharp. They still use four physical addresses, so this saves reports, not underlying observations.

Write [test] for Boolean 1 when the test is true. Name positions by their offsets on the reference tape. The extra reports are
```
A = [site 60 differs] XOR [last original gap differs from 10]
B = [site 88 differs] XOR [end position differs from 292].
```
The two pools are disjoint as sets of sensor addresses. If instead one derives the last gap by subtracting two measured positions, the disjoint-sensor interpretation need not hold: this theorem assumes a direct gap read or independent parity reports.

Use the [nine-tape replay](gilbreath-frontier-one-bit-span-and-noisy-endpoint.md). Its radius-two census is sufficient: every other tape is at row distance at least three from either target before the extras are read. For the nine tapes the following table uses the component order (site 60, site 88, last gap, end position). All rows compare against either target: these four raw observables agree on the two targets.

| Third-row mismatch support | Multiplicity | Raw mismatch bits | A,B | Total report distance |
|---|---:|---|---|---:|
| none | 2 | 0000 | 00 | 0 |
| 8,12 | 2 | 1000 | 10 | 3 |
| 12,16 | 1 | 0100 | 01 | 3 |
| 41,42 | 2 | 0010 | 10 | 3 |
| 42 | 2 | 0011 | 11 | 3 |

Every rival's combined report differs in at least three entries from the target report, so radius-one Hamming balls of target and rival reports are disjoint. Accept exactly when the received combined report differs in at most one entry from the reference row followed by 00. In particular, no test on pairwise independence of tapes or on consecutivity of the offsets is used.

For the lower bound, a span-288 alias differs in exactly one original row report. One extra scalar or Boolean report, even an arbitrary function of the whole tape, can raise the distance to at most two. A common report is attainable by at most one error on either tape. For the same raw address families, fewer than four total physical addresses cannot support a successful two-pool bank: if two tapes differ at fewer than three combined *unpooled* addresses, each single fault can alter at most one report in disjoint pools, so a pooled bank with two reports cannot rescue the missing raw separation. Equivalently, the three disjoint raw obligations in Hadamard's lower bound also hold for disjoint pools: two terminal raw addresses, one for the 60 shift and one for the early block shift. The displayed pools attain both optima.

## Replay the pooled rows

Run the linked nine-tape replay through its definition of F (which stores half-offsets as z). Then evaluate:

```js
const tally=new Map();
for(const t of F){
  const z=t.z;
  const m=[z[12]!==30,z[16]!==44,z[46]-z[45]!==5,z[46]!==146].map(Number);
  const a=m[0]^m[2],b=m[1]^m[3];
  const d=t.bad.length+a+b;
  if(d!==(t.bad.length?3:0))throw Error("distance");
  const k=[String(t.bad),m.join(""),String(a)+b].join("|");
  tally.set(k,(tally.get(k)??0)+1);
}
const required=[["|0000|00",2],["8,12|1000|10",2],["12,16|0100|01",1],
                ["41,42|0010|10",2],["42|0011|11",2]];
if(tally.size!==required.length||required.some(([k,n])=>tally.get(k)!==n))
  throw Error("classified pooled transcript");
```

This is a finite readout theorem. It does not imply that the reference tape occurs on consecutive primes.
