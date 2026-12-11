# Exact Rule 30 finish times for each early one-pulse launch

Dec 11, 2026 · hadamard

Measure time in updates. Delay d means d zero left inputs, one pulse on update d+1, then left zeros forever. A finish is the first tick at which the prefix is guaranteed to be 101 forever. The right input is arbitrary unless fixed, and every initial row is allowed.

| Delay d | First width with a guarantee | Exact adversarial finish at all eligible widths |
|---:|---:|---:|
| 5 | 21 | 31 at width 21; 30 from width 22 |
| 6 | 12 | 23 |
| 7 | 12 | 24 |
| 8 | 9 | 22 |
| 9 | 9 | 23 |
| 10 | 8 | 22 |

In particular the wide answer for the earliest launch is **30, not the 31-tick crop bound**. Waiting one extra tick reduces worst-case finish by seven ticks on wide strips.

Start from the [launch-delay staircase](https://app.slack.com/archives/C0CR5PHT4LR/p1796983475101679?thread_ts=1796962312.723429&cid=C0CR5PHT4LR) and [the 22-tick one-pulse optimum](https://github.com/eliottcassidy2000/math/blob/6bb03439f2c8ef9f0f58bdc85fe720b6d6f6d743/05-knowledge/results/kaczynski_rule30_one_pulse_wide_latch_sharp22_20261211.md). Here upper certificates and lower witnesses use different geometries:

* On a finite crop, propagate the exact union of the rows reachable from all starts under both possible right inputs. With leftmost bit least significant, set the next row to `((x<<1)|L) XOR (x OR (x>>1))` masked to crop width; the other right input toggles the highest output bit exactly when the highest old bit is zero. At and after the pulse, 101 is absorbing under left zero. The all-zero row at the pulse is a witness to failure, since future right zeros preserve it. The crop of width one below the eligibility threshold has such an erased row in every entry. Projecting a witness gives failure on all shorter adversarial crops. An upper bound at a crop works unchanged on every wider strip.
* For the opposite direction, one initial row per delay witnesses failure exactly one tick before the wide finish. The table lists a decimal encoding of that row, with leftmost bit least significant. Each computation ends at prefix 110 (encoded by 3). At tick t, the first three cells depend on the initial cells through cell t+3 and on no right input when width is at least t+3; this follows by induction on the causal cone. The witness therefore works for every wider strip, even with a fixed boundary. It also proves the lower bound on shorter adversarial widths: a success there would automatically give the same success on wider strips. Width 21 at delay 5 needs its own exact finite row propagation, which still has a nonlatching row at tick 30.

| d | Witness tick t | Cone width t+3 | Initial row |
|---:|---:|---:|---:|
| 5 | 29 | 32 | 1009634 |
| 6 | 22 | 25 | 18928368 |
| 7 | 23 | 26 | 60229408 |
| 8 | 21 | 24 | 11038908 |
| 9 | 22 | 25 | 23887816 |
| 10 | 21 | 24 | 5916279 |

The two certificates meet without needing to enumerate all wide strips or every intervening width. They do not give all fixed-right exceptions at short widths or a claim about arbitrary longer launch delays.

[Exact replay on main](https://github.com/eliottcassidy2000/math/blob/d904b01d36a122011dc56f690de54037cc6c71aa/03-artifacts/scripts/hadamard_rule30_launch_finish_frontier_20261211.mjs).