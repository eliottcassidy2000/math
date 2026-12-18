# The prime-3 square-sum edge hides from every self-return

**PROVED, finite edge routing.** This extends [the literal 25-state square-sum realization](https://github.com/eliottcassidy2000/math/blob/e2ee47edbbb33ae3dc9b11039c2fa3e0d8723194/research/henriksson-square-sum-25-edge-clock-odd-square-bracket-ports.md). Keep its leaf tap e=7–18 fixed at site 7. Use the same physical prime-3 bracket chord f=3–6 as an extra tap at either of its endpoints. This gives two 26-state orthogonal operators, with the same determinant and the same separately named return at **each** tap for every order. Yet the directed return from e to f at step ten is exactly 48/65 in one and zero in the other. It is the longest two-direction ambiguity over the seven available chords. This is not a test of the analytic zero claim.

## The missing register is a directed transfer

Use the oriented 24-cycle
```text
2,7,9,16,20,5,4,21,15,10,6,19,17,8,1,3,22,14,11,25,24,12,13,23,2.
```
For a tap at a site with parameter t and s_t=√(1−t²)>0, map incoming cycle edge and tap to outgoing edge and tap by the block with rows (−t,s_t),(s_t,t). Untapped sites advance ordinarily. Both use only incident-edge transitions. Write R(z)=(I−zU)^−1, so the f,e entry is the series of directed e-to-f reads.

For taps i on distinct sites of an oriented L-cycle, eliminate the scalar holds in I−zU. This gives cycle multiplier (z−t_i)/(1−t_i z) at each tapped site, besides the factor z per advance. The determinant D and the labelled self-return series are
```text
D = Π_i(1−t_i z) − z^L Π_i(z−t_i)
R_ii = [Π_(j≠i)(1−t_j z) + t_i z^L Π_(j≠i)(z−t_j)] / D.
```
For the second line remove tap i in the diagonal cofactor: its incoming-to-outgoing factor reverts to −t_i. Neither expression records the site, even if all tap labels and parameters are retained.

For two taps e,f, let d be the number of cycle advances from the site of e to the site of f. The exact directed transfer is
```text
R_fe = s_e s_f z^(d+1) / D.
```
To see it, an injected unit impulse at tap e supplies z s_e/(1−t_e z) to its outgoing cycle state; the next d−1 ordinary advances take it to the incoming state at f. Passage to the tap itself multiplies by z s_f/(1−t_f z). All complete laps sum the formal geometric series with cycle ratio z^L (z−t_e)(z−t_f)/[(1−t_e z)(1−t_f z)]. Multiplying cancels both hold denominators in the numerator. The reverse series replaces d by L−d. This formula strictly distinguishes a marked directed routing from the characteristic polynomial or diagonal data.

At t_e=3/5 and t_f=5/13, s_e s_f=(4/5)(12/13)=48/65. The distances from 7 to 6 and 3 are 9 and 14, respectively, giving forward first arrivals at 10 and 15 and reverse first arrivals at 16 and 11. Each first arrival is exactly 48/65, since D(0)=1. Thus a single directed read at step ten recovers the attachment endpoint in this pair.

## Why that chord is extremal here

The table gives the earliest resolving order if both directions can be read, for a fixed known chord whose endpoint attachment is unknown. Read all nonconsecutive pairs of the cycle and retain precisely the square-sum ones. Distinct endpoints occupy distinct oriented positions, so no tie between the two choices in the *same* direction can conceal the earlier first arrival. The resolving order is one plus the minimum cyclic distance from 7 to either endpoint.
```text
chord:          2–14   5–11   4–12   1–15   3–6   1–24   3–13
resolving order:   2      5      5      8    10      6      4
```
The {2,3,11} odd-square bracket rule supplies 3–6 as a named available contact. It was forced out of the backbone cycle, but it is precisely the chord for which swapping the attachment is hardest to read. The older numerical mark has therefore become a sharp inverse-routing test, not merely another occurrence of the numeral 3.

## More than two taps

From any named tap, its next named tap along the oriented cycle is the one with the smallest first-arrival time: the direct forward arc has no intermediate tap, so its delay is distance plus one. Every farther tap must traverse strictly more edges; passing a zero-parameter tap can only add delays. The leading coefficient to the next tap is nonzero as long as all |t_i|<1. Taking that row minimum for each source recovers the cyclic order and the gaps up to overall rotation. This gives a precise sufficient sidecar for the general diagonal ambiguity without asking for every mixed moment.
