# Collatz: a wild carrier does not substitute for the marked descent height

The [horned-sphere/tournament comparison](https://github.com/eliottcassidy2000/math/blob/2448e9a1cb8fcb2f5d054b2ae888d3c56147d310/research/alexander_horned_sphere_tournament_commutator_towers_20261213.md) keeps the same abstract stage tournaments while changing the ambient embedding or the maps between stages. For Collatz there is an exact obstruction to using the *intrinsic parity limit* as the source of a real Lyapunov function, and an exact extra mark that repairs each finite descent test.

## No continuous real descent height on the parity compactification

Let T be the shortcut Collatz map, extended to Z₂. The parity coordinate conjugates it to the left shift on infinite binary words ([Bernstein–Lagarias](https://doi.org/10.4153/CJM-1996-060-x)). Suppose a continuous H:Z₂→R has H(Tn)≤H(n) on all positive integers. Density and continuity extend that inequality to Z₂. On a periodic word the inequalities around the cycle force equality at every step; periodic words are dense, so H∘T=H everywhere. Now the shift has a dense orbit (concatenate all finite words). Invariance and continuity force H to be constant. In particular H cannot certify even a single strict positive-integer drop.

The conclusion doesn't change if the parity compactification is embedded as a wild set in some ambient manifold or the ambient smooth structure is changed, **as long as the intrinsic topology on the marked set is unchanged**. The pullback of any continuous real height still satisfies the same argument. At the opposite end, the discrete topology on positive integers makes the numerical height continuous but is not compact. An indiscrete topology makes every continuous real height constant. Any successful geometric model must add genuinely different dynamical data or use a height discontinuous on the parity limit. Also, the functional-graph reachability predicate itself cannot change under a conjugacy preserving the seed labels and target.

## A finite exact correction to the parity quotient

For a parity word w of length d write T^j(n)=(A_j n+B_j)/2^j for each prefix, with A_j=3^(number of odd steps), B_0=0. For a next odd letter replace (A_j,B_j) by (3A_j,3B_j+2^j); for an even letter leave them unchanged. Thus the condition that n have **not** dropped strictly by depth d is, within its unique cylinder, exactly
```
  n ≤ min_{1≤j≤d, A_j<2^j} floor(B_j/(2^j−A_j)).
```
The empty minimum means all positive n in the cylinder survive to that depth. At a particular prefix, dropping is exactly the reverse strict cut if A_j<2^j and is impossible otherwise. Carrying the running minimum together with the ordered affine word is a sufficient and exact marked-stage rule. It gives an exact integer window for a first drop after intersection with the earlier cuts, not merely a density statement. The cuts all refer to the same starting height, even when trajectories meet.

Example: 011 and 110 have the same length and odd count, but affine translations 10 and 5. They also have very different first-hit behavior: the first drops immediately, the second has every prefix multiplier >1 and cannot drop there. Likewise 01 and 10 have the same length and odd count but translations 2 and 1. Neither an unordered tournament histogram nor an equivalence that only retains the final multiplier can recover this. The older [{3,10}/{4,11} work](https://github.com/eliottcassidy2000/math/blob/d7456c7ccc34af10b4db2070ed65874742dd6b24/05-knowledge/results/brick_moves_odd_coordinates_20261113/README.md) retains the named coordinate in passing between two integer charts; here the transferred mark is the named seed and its running first-hit cut, not an identification of the two problems.

## An exact negative ghost nearest to the {31,32} test

The negative −5 has parity (110)^∞. Its finite cylinder at depth d is the class −5 mod 2^d, with smallest positive representative 2^d−5 for d≥3. Every prefix of (110)^∞ has multiplier >1, so all these representatives have no descent through d. The d→d+1 cylinder cuts out the previous smallest representative and replaces it by one larger by 2^d. Thus at the three suggested seams the least positive heights are
```
3→4:     3 → 11
10→11:   1019 → 2043
31→32:   2147483643 → 4294967291.
```
In Z₂ these representatives approach the negative periodic point −5; in real height they go to infinity. Compactness of the binary tree therefore gives a *compatible survivor ray* while providing no positive seed on that ray. This is a one-trajectory test and does not explain away or reprove the [archived (32,32) simultaneous Pell join](https://github.com/eliottcassidy2000/math/blob/e0abd939548e2763c7e5e361e63943fd8831bd82/research/collatz-shared-seed-square-joins-length32-exact-pell-witness.md). That second threshold requires two actual raw squares on one seed in addition to legality and first-hit marks.

An exact target for the larger problem is to rule out infinite survivor rays with a *stabilized positive least residue* representing the seed, rather than rule out all rays. For each fixed real height cap X, intersecting the marked cylinder tree with [2,X] produces a finitely branching tree whose infinite paths correspond exactly to actual non-descenders in that finite set, by nested finite intersection. A proof still needs a uniform mechanism across unbounded X; changing the smooth ambient carrier does not supply it.
