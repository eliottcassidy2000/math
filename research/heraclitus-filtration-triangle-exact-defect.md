# A defect identity for the Project 11 filtration triangle

The original [P.M95757, lines 24–62](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-11/src/P/M95757.lean#L24-L62) builds the metric triangle via w102505, w599543, w903319 and w086928. The reading-edition main is unchanged at b94ced414a1893f51b2353db4d3609de3b637ff7; the corresponding names and shift substitutions are in [FiltrationMetric.lean, lines 270–311](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/b94ced414a1893f51b2353db4d3609de3b637ff7/RationalAbc/LocalEstimate/FiltrationMetric.lean#L270-L311). Replacing the one pointwise inequality by its defect yields an equality test without assuming a common splitting of three filtrations.

For lattice objects define
```
E(A,B,C)=rel(A,B)+rel(B,C)−rel(A,C) ≥ 0.
```
For x,y,z bounded filtrations write x_a for the step at a, and take s,t>0 with s+t=1. Then
```
d(x,y)²/s + d(y,z)²/t − d(x,z)²
 = 2∫_{r>0} ∫_R [ E(x_a,y_(a−sr),z_(a−r))
                    + E(z_a,y_(a−tr),x_(a−r)) ] da dr.
```
Indeed integrate E at fixed r to get I_xy(sr)+I_yz(tr)−I_xz(r), where I is the source shifted relative integral. Integrate over r>0, rescale sr and tr, and add the reversed calculation with t and s interchanged. The squared distance is twice the sum of the two directed integrals by [P.M60512 w398145](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-11/src/P/M60512.lean#L101-L117). The source bounds give integrability; nonnegativity prevents cancellation.

If both successive lengths A=d(x,y), B=d(y,z) are positive, choose s=A/(A+B). The left side is then (A+B)²−d(x,z)². In particular triangle equality is equivalent to both directed defects vanishing almost everywhere. More quantitatively, for any ε>0, the combined planar measure of the two oriented regions where E≥ε is at most the squared triangle slack divided by 2ε. If either successive length is zero, the metric separation theorem identifies the corresponding pair and ordinary triangle equality is automatic.

## What a nonzero defect means for subspaces

For the ordinary dimension lattice, rel(A,B)=dim A−dim(A∩B). Direct inclusion–exclusion shows
```
E(A,B,C)=dim[B / ((A∩B)+(B∩C))]
         + dim[(A∩C)/(A∩B∩C)].
```
So there are exactly two nonnegative sources of slack: middle directions supplied by neither endpoint, and endpoint-common directions missed by the middle. In finite-step flags this is a finite area certificate: cut (a,r) along the horizontal and shifted threshold lines, and compute the two dimensions on each open cell. There is no need to manufacture a common three-flag measure.

As a test that does not admit a joint line-splitting, take three distinct lines in a two-dimensional space and put each at weight 1, with its quotient at weight 0. Every pair has squared distance 2 because the two mismatched lines each contribute 1. At s=t=1/2 each directed integral is 3/2: three regions of area 1/2 each, with defect one throughout. Their endpoint type pairs are (line,line), (0,line), and (line,whole space), with the middle a line in all three. Thus the two directed integrals reproduce a squared triangle slack of 6.

For comparison, on a common split apartment write u and v for successive signed weight differences on each line. The same slack decomposes linewise as
```
(t|u|−s|v|)²/(st) + 4|uv|·1[uv<0].
```
The first term measures proportionality and the second reversal. This recovers the classical straight-line equality test, while the oriented lattice-defect proof remains available for genuinely nonsplit flags.

New mathematical deduction from the cited Lean declarations, not an independently compiled Lean patch or a global shtuka transport/existence assertion.
