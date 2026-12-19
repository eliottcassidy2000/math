# Row 73: physical-fault lower bound, independent of transmission count

Consider the [same finite eight-row panel and exact localized tape witnesses](https://github.com/eliottcassidy2000/math/blob/125a4a2a87e2a33c4330072770b099be645a85a7/research/riemann-gilbreath-row73-five-reports-seven-bits-six-cells.md). Count Hamming distance at the *physical readings*, before any XOR encoding. Whole-cell distance charges one unit if any integer digit differs. A fixed bank of physical distance d must contain at least **4d + ceil(3d/2)** distinct reads, even if it can read whole integer cells and transmit arbitrarily many reports. In particular a bank correcting one adversarial physical read requires at least **17 reads**. This does not claim sufficiency of 17.

The four disjoint late witness regions each need d readings, since their tapes disagree nowhere else. In the early region take from the cited enumeration the first, second and eighth splices (indices 0,1,7). No whole cell sees all three. Hence one early reading supplies at most two of the required 3d hits. This is a three-witness incidence certificate, not a linear-code bound: later parity encodings cannot create information about an error on a physical input. If a bad tape differs on fewer than 2e+1 reading positions, its e-ball and the actual tape's e-ball intersect before encoding, so e adversarial errors cannot be corrected by any downstream processing.

The early incidence bound is sharp on *the nine supplied early witnesses* at d=3, not on the full panel: choose (153,1,3), (154,1,3), (153,39,4), (153,55,1), (136,22,2) in append, depth, zero-based digit notation. Their witness masks are 509,509,18,343,190, and each of the nine witnesses is hit at least three times. A full proof at 17 must still exclude other bad tapes. In fact three tested banks made by adding the literal late reads and two nearby hits in each late witness region all retain a full bad tape differing in only one observed digit. That is why the displayed bank is only a lower-bound witness calculation.

## Recheck the certificate

Run the JS from the cited replay; append this block after the physical signatures have been assembled. The masks include all changed digits: cells are bounded by 36 and the measured observations already fix bit 0.

~~~js
const capMask = (1<<0)|(1<<1)|(1<<7);
for (const a of columns.values()) {
  const union = [...a].reduce((x,y) => x|y,0);
  if ((union & capMask) === capMask) throw Error("cell sees all three");
}
const named = [[153,1,3],[154,1,3],[153,39,4],[153,55,1],[136,22,2]];
const observed = named.map(([n,r,b]) => columns.get(n*84+r)?.[b] ?? 0);
if (observed.join() !== "509,509,18,343,190") throw Error("mask mismatch");
for (let i=0;i<9;i++) {
  if (observed.filter(x=>((x>>i)&1)).length < 3) throw Error("uncovered witness");
}
~~~

The guarantee concerns these finite constrained tapes. It does not prove Gilbreath and is separate from the nine-transmission result for one corrupt XOR report after clean physical input.