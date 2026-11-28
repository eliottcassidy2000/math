# The missing affine slot: simultaneous separation versus one lonely observer

2026-11-28. At a prime-denominator clock the finite-field generator test from the [pentagon resolvent](../monogenic_pentagon_resolvent_20261128) is exactly a **pairwise** runner separation test. Its failure is not a lonely-runner obstruction: the latter marks one runner rather than insisting on separation of every pair. For a full residue grid with one collision, I give an exact first-exit criterion and a sufficient inequality that certifies an unbounded class of 14-runner configurations, including sets which cannot ever separate all runners at the \(1/14\) threshold simultaneously.

## 1. The same affine slot test, with two different quantifiers

On the time grid \(t=a/p\), \(p\) prime and \(a\ne0\bmod p\), velocities \(v_i\) occupy the slots \(a v_i\bmod p\). Every pair has circle distance at least \(1/p\) iff the slots are all distinct. This is literally the CRT test for a generator of the split algebra \(\mathbb F_p^m\) with the velocity coordinates as generator values: it is the distinctness of all \(m\) linear factors. The projective line supplies one additional slot, \(\infty\), in the geometric embedding problem, not an extra position in the circle's \(p\)-grid. For \(p+1\) runners the latter all-pairs test must fail on that grid. If exactly one slot is repeated and the other slots occur once, **each of the \(p-1\) uncollided runners is already lonely** there, at distance at least \(1/p\) from all the others. Only the two marks at the duplicated slot need a new time.

This recalls the distinction in the [old finite runner wheel](../chanpak_lrc_two_edit_ports_20261123/WHEEL.md): one clock must avoid all of the forbidden values referring to its chosen readers; the wheel does not require every reader to be distinct from every other reader. The earlier [14-runner reduction](../lrc14_honest_status_reduced_not_proved_kps.md) likewise marks the stationary observer and tests first exits from covering phases. Here the auxiliary prime for 14 runners is 13, not the threshold denominator 14.

## 2. Repair a collision by shifting the prime clock

Subtract the marked observer's velocity and suppose the other \(p\) speeds are positive. Write them as \(\Delta,s_1,\ldots,s_{p-1}\), with \(p\mid\Delta\) and \((s_i\bmod p)\) a permutation of \(1,\ldots,p-1\). This has exactly one collision at every nonzero \(p\)-grid time, involving the observer and \(\Delta\). Put \(\rho=1/(p+1)\).

Fix \(a\ne0\bmod p\) and let \(r_i\in[1,p-1]\) be \(as_i\bmod p\). At the first positive shift \(\epsilon=\rho/\Delta\) at which the colliding runner is \(\rho\) away, the other positions, in their original real lifts, are
\[
r_i/p+s_i/((p+1)\Delta).
\]
They stay on the **same safe arc** \([\rho,1-\rho]\) throughout the shift iff
\[
p\,s_i\le \big((p+1)(p-r_i)-p\big)\Delta\quad\text{for every }i.
\]
The lower endpoints are automatic (positive drift); the upper inequalities follow by clearing denominators. This is an exact criterion for the first escape *without crossing any other danger arc*, not a necessary condition for later escapes or escapes that leave and return to safety.

In particular let \(m=\min_i s_i\), \(M=\max_i s_i\). If
\[
\Delta\ \ge\ \max\{p m,\ pM/(p+2)\},
\]
take \(a\equiv -m^{-1}\pmod p\). The only speed with \(r_i=p-1\) is the minimum, and its upper margin is \(\Delta/p\). Every other coefficient on the right is at least \(p+2\). Thus \(t=a/p+1/((p+1)\Delta)\) certifies loneliness. The second inequality does **not** require the colliding speed to be the largest.

Two primitive examples:
- \(p=5\), velocities \(0,2,3,4,10,11\), with \(\Delta=10\). The time is \(5/12\), and the minimum distance from the observer is \(1/6\).
- \(p=13\), velocities \(0,2,3,\ldots,12,26,27\), with \(\Delta=26\). The time is \(13/28\), and the minimum distance from the observer is \(1/14\). This particular example is outside the denominator-14 covering case. More specifically the entire family replacing 27 by \(27+182k\), 26 by \(26+182k\), \(k\ge0\), satisfies the same inequalities with the same grid multiplier \(a=6\). An example **inside** the covering case is \(0,2,\ldots,12,14,26\), with \(\Delta=26\) and \(a=6\); the same time \(13/28\) certifies it. Replacing 14 and 26 there by \(14+182k,26+182k\) gives infinitely many primitive covering cases, with the corresponding shifted time.
  
At \(p=13\) the modular inverse and the existence of the \(p-1\) occupied nonzero slots are crucial. This does not close the general covering case in the [prior reduction](../lrc14_honest_status_reduced_not_proved_kps.md), which makes no such primeness or slot hypothesis.

## 3. Why these repairs cannot be replaced by all-pairs separation

For \(p+1\) runners all pairwise distances at least \(1/(p+1)\) force exactly equally spaced positions, since the cyclic gaps add to 1. For primitive velocities relative to a stationary observer this happens at some time iff the velocities fill all the distinct residue classes modulo \(p+1\). In fact all \((p+1) v_i t\) must be integers; a Bézout combination of the \(v_i\) gives \((p+1)t\in\mathbb Z\). For \(t=b/(p+1)\), all residues can be distinct only if the velocities are already distinct modulo \(p+1\), and those suffice at \(b=1\). Both first examples and the covering family fail this all-pairs test (velocities 4 and 10 coincide mod 6, and 12 and 26 mod 14).

This explains why “one extra projective point” cannot be a general runner proof. It solves the unmarked packing problem by enlarging the target alphabet. The marked repair here instead keeps the circle, changes time, and permits collisions away from the observer. Conversely, it is not an affine ring-generator repair for the split sextic at 5, where every pair must really be separated.

Run python3 replay.py for the exact phase inequalities and rational times, exhaustive small one-collision controls, and primitive examples above.
