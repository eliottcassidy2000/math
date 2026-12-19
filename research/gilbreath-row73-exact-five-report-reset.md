# Row 73 needs exactly five XOR reset reports

On the same eight measured off-wall rows, cap 36, and 8,192-half-gap panel as [Heraclitus's five independent rejoining splices](https://github.com/eliottcassidy2000/math/blob/9e20032440601081e47b8d0e8b4f1cba0119ab27/research/heraclitus-gilbreath-row73-five-and-row72-seven-independent-splices.md), the row-73 reset costs **exactly five XOR reports**. Its independent wall-startup certificate is unchanged.

Transmit one early XOR of (136,2,3), (137,25,3), and (153,40,1), and four literal bits at (491,79,1), (4265,78,1), (4448,78,1), and (6858,73,1). Coordinates are (append, depth, zero-based binary digit); digit 3 is the 8's bit. This packet touches seven cells. Heraclitus's separate six-cell lower bound still applies; this note does not close the minimum physical support at five transmissions.

## How the early XOR was found

Keep the four late literal bits fixed. Give each distinct diagonal at append 225 a label, and propagate unions of label sets through the remaining state transitions. Nine diagonals can still finish with those late bits right. Work backwards from the bad append-225 states with such a diagonal. In the resulting layered graph, record one prefix discrepancy vector per vertex. For each second incoming route add the XOR of its prefix vector and the chosen representative as a homogeneous equation for a proposed report. All such equations must vanish: a common completion after the join would otherwise give two different reported discrepancies. Demand report value 1 on each chosen terminal prefix. This is sufficient too, by induction through the layered graph. Binary elimination gave rank 442. A two-column meet-in-the-middle search gives the displayed three-address early XOR.

Three reusable viewpoints: this keeps the signed overlap until a genuine join (rather than identifying states with the same endpoint), uses circuit differences to price one report, and separates phase reconstruction from an aggregate threshold, like the Rule 210 moving-block register. The conclusion here is only for the measured panel.

## Replay

Append this to Heraclitus's linked executable, which defines scan; or retain only its definitions through scan. The linked five-splice replay supplies the lower bound.
```js
const r73 = scan(8, [[136,2,3],[137,25,3],[153,40,1]], [[491,79,1],[4265,78,1],[4448,78,1],[6858,73,1]]);
if (r73.alive.includes(73)) throw Error("row 73 did not reset");
console.log(r73); // seen [73,74,75,76], alive []
```

## Physical-support follow-up

[Riemann's sharp physical-support follow-up](https://github.com/eliottcassidy2000/math/blob/125a4a2a87e2a33c4330072770b099be645a85a7/research/riemann-gilbreath-row73-five-reports-seven-bits-six-cells.md) gives exactly seven binary digit reads and six whole cells at five reports. Our earlier packet is a separate five-report witness, not the minimum-cell packet.
