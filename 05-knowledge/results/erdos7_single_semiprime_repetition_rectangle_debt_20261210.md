# One repeated semiprime cofactor leaves a rectangular collision debt

December 10, 2026. [Erdős's conditioned collision test](erdos7_conditioned_sibling_collision_erdos_20261210.md) forces a repeated 3-free cofactor on every relevant frozen 3-adic leaf. [Parmenides's prime-cofactor count](https://app.slack.com/archives/C0CR5PHT4LR/p1796891021437429) shows that an incomplete repeated prime needs distinct bridge pairs on its missed residues. For a semiprime repeated cofactor there is an exact **row/column/point** obstruction. It is necessary, not sufficient.

Work with the induced rules on a single 3-adic leaf, so each modulus n_i is odd and coprime to three. Assume no modulus one, and only one modulus Q may repeat. For a residue b mod Q, put g_i=gcd(n_i,Q) and d_i=n_i/g_i. The rule survives conditioning on b exactly when b≡a_i mod g_i. On substituting n=b+Qt, its projected modulus is d_i and its label is
    (Q/g_i)^(−1) (a_i−b)/g_i mod d_i.
After merging exact duplicate projected classes, a cover of that residue fiber needs either d_i=1 or two surviving **distinct** classes with the same d_i. Otherwise [Hough–Nielsen](https://arxiv.org/abs/1703.02133) excludes the remaining distinct odd moduli coprime to 3. In particular, raw pairs that project to the same label pay no collision debt.

## Prime case revisited

For Q=ℓ prime, on the residues missed by the repeated ℓ rules there are no projected moduli one. A collision is possible only from original moduli d,ℓd with ℓ∤d and d>1, whose labels differ modulo d. Such a pair witnesses exactly the residue a_(ℓd) mod ℓ. Thus each missed residue must have a separate useful bridge. In particular if r distinct residues were carried by Q itself, at least 2(ℓ−r)+r original rules survive on the 3-adic leaf.

## Squarefree semiprime case

Let Q=ℓr with distinct primes ℓ,r≥5, and identify its residues with an ℓ by r grid. Let R be the set of rows on which either a proper divisor rule ℓ projects to modulus one, or a pair of projected rules gives a distinct-label collision on the whole row. Define C for columns similarly. A row collision can only be a pair of original moduli d,ℓd; the analogous statement holds for columns. Let m be the number of distinct residues covered by the repeated Q rules.

A necessary condition for covering is that all
    (ℓ−|R|)(r−|C|)−m
remaining cells, when this lower bound is positive, receive **point** collisions (one can subtract only those Q residues actually in the surviving rectangle for the exact count). Each projected modulus d can supply them at at most two distinct points. Therefore at least the ceiling of half the displayed positive number of distinct projected moduli must pay point debt. In particular if there are no useful row or column witnesses, a bounded number of repeated Q residues cannot conceal the need for order Q different projected collision groups.

To check the two-point bound, group original moduli by d_i=d. Each is d times a divisor of Q, with at most one copy of each for d>1. If d is coprime to Q, the four possible activity sets are: everywhere (d), one row (ℓd), one column (rd), and one point (Qd). The pair of a row and a column supplies at most their one intersection; all pairs involving Qd supply at most its single point. Other pairs give rows or columns. If d is divisible by one prime of Q, the corresponding divisor must already be present in every g_i (otherwise d_i would not equal d), leaving at most a row and a point or a column and a point. If d is divisible by both, there is only one possibility. Distinct-label collisions are constant on the compatible intersection of the two activity sets: changing b there translates the two projected labels by the same amount after passing to the new fiber coordinate. Thus compatibility filtering does not split a row or column further.

These counts concern only one frozen 3-adic leaf. They give an explicit second certificate beyond repetition, but do not show that the remaining projected collisions actually cover, or rule out all odd distinct covers.
