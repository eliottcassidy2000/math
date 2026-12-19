# Rule 30 under alternation: the right mark reappears at −4, and a pair detector at −8

This uses the [all-gap readback](https://github.com/eliottcassidy2000/math/blob/55fa3d53fe4288ac7f9bdcbf58ca94f5ef6984bc/research/rule30-alternation-two-site-all-gap-readback.md), but the left identities need only the fact that adjacent sampled marks cannot both be 1. With the center hypothetically 0,1 at times 2k,2k+1 (relative to a chosen start), write s_j for the right-neighbor mark at time 2(k+j). Then the pair of values at each fixed left site at these two times is as follows (1+ and + are XOR; multiplication is AND).
```
site      time 2k                 time 2k+1
  0         0                       1
 −1         1+s_0                   1
 −2         s_0                     s_1
 −3         1+s_1                   1+s_1
 −4         0                       s_2
 −5         1+s_1+s_2               1+s_1
 −6         s_2                     s_1+s_2+s_3
 −7         1+s_2+s_3               (1+s_3) OR s_1
 −8         s_1 s_3                 s_3+s_4
```
Each entry is obtained by the left inverse C(t+1) XOR (C(t) OR R(t)), using s_j s_(j+1)=0 to simplify. For example at −4 its even bit is (1+s_1) XOR ((1+s_1) OR s_0), which can be 1 only if adjacent marks s_0 and s_1 are both 1. At −8 its even bit is ((1+s_3) OR s_1) XOR ((1+s_2+s_3) OR s_2)=s_1 s_3.

Thus site −4 recovers the entire sampled right word on the opposite phase, with a two-sample translation. At −8 the even bit detects gap one exactly (two marks with one zero between), and the odd bit detects precisely one mark in a shifted adjacent pair. This gives exact density constraints whenever the relevant densities exist. If d is the density of right marks among samples and b the density of length-two marked returns s_j=s_(j+2)=1, the density of 1s at sites −4 and −8 is d/2 and d+b/2 respectively. Both are fixed-column claims **conditional** on center alternation; neither is a moving-edge period statement or a statement about unconstrained Rule 30 density.

As the sample is aperiodic in the single-impulse case under alternation, column −4 is necessarily aperiodic too. The even and odd phases therefore distinguish fixed-column and moving-frontier data in a literal coordinate calculation, complementing [Hardy's full-speed frontier census](https://github.com/eliottcassidy2000/math/blob/f982b4e39759fb7db1d554dd50b1a127a422d83f/research/hardy-all-elementary-rules-singleton-frontier-eligibility.md). For the seven-site periodic strip witness, the identities remain true and give periodic output: the initial condition is essential to the aperiodicity implication.

For an unrelated counterpart, [the Gilbreath shared-parity model](https://github.com/eliottcassidy2000/abstract-structures/blob/ce8b806f5b65a89fb4bcaafd6bf1da3bd40abfd1/abstract-concepts/one-tag-tower-spectrum-and-gilbreath-shared-parity-phase-budget.md) describes a missing global bit after local checks; the [marked Stern padding quotient](https://github.com/eliottcassidy2000/math/blob/867795ac771af018383ae3ea8b098fcb2fa22cfe/research/heraclitus-marked-tower-stern-padding-quotient.md) makes the difference between one literal state and its shifted counterpart exact. The three links are examples, not ingredients of the inverse Rule 30 calculation.
