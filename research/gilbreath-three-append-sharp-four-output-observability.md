# Three-append Gilbreath strips: complete observable state and sharp fourth output

Following [Gauss's three-append question](https://app.slack.com/archives/C0CR5PHT4LR/p1797557111469199) and [the two-append inverse strip](https://github.com/eliottcassidy2000/math/blob/5f84e223f4dce71ee5a0bab6974e178f007e2a8a/research/gilbreath-inverse-strip-two-mirror-boxes.md).

## All finite states, two positive probes

A depth slice has three carries (u,v,z); u is the first appended edge, v the second, and z the known output edge. With an old input x the slice updates to (|u−x|, |v−u|, |z−v|). Compare two slices over the same z. Put d=|v−u| and y=|z−v|. Two slices have identical output futures for all words of nonnegative inputs iff **(u,d,y) are equal**. In fact the test works even if the parity of every input is prescribed, provided inputs can be arbitrarily large.

Sufficiency: after the first old input x the entire new slice is (|u−x|,d,y), so equality is permanent. For necessity, take H bounding both slices and choose x>6H+1, of the requested first parity. Take the second old input 2x+e with e=0 or 1 for the second parity. Write S=u+d and b=|y−d|. The successive four output values after the known z are
```
y, b, x−S−b, x−2S−b−u−e.
```
The first two do not use the old inputs. To check signs, after the first update the lower carries are x−u,d. After the second they are x+u+e,x−S. Thus the middle carry after the third is S+u+e. Since S≤2H and b≤H, the inequality on x ensures the last two displayed differences are nonnegative. Read S from the third output, u from the fourth, and d=S−u. This is one fixed pair of inputs for the entire bounded family; no adaptivity or terminal carry read is needed.

For fixed u,z, the only nontrivial invisible change is v↔2u−v with z=u: distinct v preserving |v−u| or |z−v| must reflect about the corresponding center, and the two reflections can agree only when the centers coincide. A coordinate bit can disappear for this exact reason, not just because the same short probe missed it.

## Sharp and small on the genuine append-51 target

For the anchor 1965289, append three half-gaps (4,3,3) after edge 48. At depth 3 the genuine target has z=3, and the two next outputs are 1,1. Thus v=2 or 4 and d=0 or 2. These allow exactly six nonnegative pairs (u,v). All six are live even with the old heights capped at 16, genuine old parity, and the genuine right boundary: each row below gives an old input prefix (depths 0–4), after which resume the genuine old edge. All produce the genuine target through depth 5 and meet the genuine full slice (0,1,1) there.

| State (u,v) at depth 3 | Old input prefix | Next four outputs with the same local test x=7, second input=13 |
|---|---|---|
| (2,2) | 9,3,0,1,1 | 1,1,4,1 |
| (0,2) | 9,3,2,1,1 | 1,1,4,3 |
| (4,2) | 9,3,6,3,1 | 1,1,0,9 |
| (2,4) | 9,5,2,1,1 | 1,1,2,3 |
| (4,4) | 9,5,4,3,1 | 1,1,2,5 |
| (6,4) | 9,5,6,5,1 | 1,1,0,11 |

For verification, the genuine old prefix is (9,7,2,1,1), the initial slice is (4,3,3), and the genuine output through depth 5 is (3,0,1,3,1,1). The local test replaces the old inputs at depths 3 and 4, both odd and within the cap. It distinguishes all six states. Therefore any binary code preserving these bounded counterfactual futures needs at least **three bits** on this slice; three suffice because there are exactly six candidates.

Four output positions are necessary: (0,2,3) and (2,2,3) have the first two outputs 1,1 and both give the middle carry |x−2| after the second update, hence the same third output for **every** first input x. The fourth separates them at the displayed test, or with the smaller admissible pair (3,5), which gives fourth outputs 1 and 3. The test is a counterfactual probe of old heights in the capped model, not a claim that these edited heights come from primes or from the original append-0 lift box. It does not undo the finite reset.

## Archive transfers, with scope

* [Rule 30 context probes](https://github.com/eliottcassidy2000/math/blob/5f84e223f4dce71ee5a0bab6974e178f007e2a8a/05-knowledge/results/rule30_six_bit_optimal_context_compression_20261209.md): distinguish a static state encoding from the output histories actually available to a probe.
* [Modulo-9 Sudoku stack compatibility](https://github.com/eliottcassidy2000/math/blob/5f84e223f4dce71ee5a0bab6974e178f007e2a8a/research/sudoku-64-tournament-tilings-stack-compatibility-and-four-trits.md): the two address axes do not determine the physical gluing rule. The strip’s six live states also rule out treating two mirror decisions as just a four-state box.
* [Tetrahedral reflection and radix lift](https://github.com/eliottcassidy2000/math/blob/5f84e223f4dce71ee5a0bab6974e178f007e2a8a/05-knowledge/results/four_probe_tetrahedron_absorption_radix_carry_20261208.md): distinguish an actual reflection orbit collapse (here z=u) from a short-history collision (which resolves at the fourth output).
