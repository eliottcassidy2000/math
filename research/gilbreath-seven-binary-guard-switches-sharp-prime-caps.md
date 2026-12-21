# Seven binary guard phases force literal switch ownership

For the three undilated palettes (54,156), (78,132), (1152,1158), the exact prime caps on *optional holes only* are 67, 47, 53 when exactly seven named primes each have two phases and all other phases are fixed. Compare [Euler's optional bounds without fixed ownership](https://github.com/eliottcassidy2000/math/blob/a08dfc9ed03283c8b89d596fd485fcc09b88be7e/research/gilbreath-optional-guard-prime-cap-frontier.md) and his [full-background seven-phase construction](https://github.com/eliottcassidy2000/math/blob/c0dcb9f8c8281f4aab2dabed23af818aba9740d1/research/gilbreath-seven-crt-switches-cutoff-521-523.md).

## Rigidity at the information limit

Suppose there are s switches and s varied primes with at most two phases each. A fixed residue cannot guard an optional site that is wanted in some word. A vector of the s phases can realize at most one word: words differing on a switch disagree on whether the same site must be spared or hit. Thus all 2^s phase vectors are used, bijectively onto the words. A fixed phase of one prime occurs on exactly half the vectors, so it cannot hit optional sites from two switches: only one quarter of the words permit both hits. It cannot hit both sites of the same pair either. Every phase must cover at least one switch, since in every word s sites need guards from s primes. Each phase therefore fixes exactly one switch choice. The two phases of a prime must be opposite choices of the *same* switch (otherwise the two corresponding output half-cubes intersect). The primes cover the switches bijectively.

More generally, suppose varied primes have phase counts r_i with product 2^s. All r_i are powers of two, say r_i=2^a_i. The same counting bounds each phase of prime i by a_i switches. Since sum a_i=s, each state hits exactly a_i switch sites. For every combination the groups of switches hit by different primes are disjoint and cover all s. Fix the phases of all other primes and vary just one: the group of switches assigned to it cannot change because it must be their complement. This gives a fixed partition of the s named switches into registers of sizes a_i, each using all assignments for its own group. The argument uses exact saturation, not an assumption that primes originally had named ownership.

## Checking the three palettes

In half-offset units let S=(A+B)/2 and a=A/2. The switches are (jS+a,(j+1)S−a) for 0≤j<7, and the nine permanently wanted sites are jS (0≤j≤7) and 7S+a. An eligible prime for switch j distinguishes its two residues from each other and from the other 21 site residues. Masks use bit j for switch j. All eligible primes up to each claimed cap, with witnesses:

| (S,a) | prime:eligible mask | prime match for switches 0 through 6 |
|---|---|---|
| (105,27) | 23:28,31:127,37:127,43:127,47:127,59:62,67:28 | 31,37,23,43,67,59,47 |
| (105,39) | 17:8,29:62,31:127,37:127,41:127,43:127,47:28 | 31,29,37,17,47,41,43 |
| (1155,576) | 23:8,29:28,31:127,41:127,43:127,47:127,53:127 | 31,41,29,23,43,47,53 |

Reproduce a row by testing every odd prime through its largest entry and comparing the two residues to one another and to the other 21 sites. Below the stated threshold there are six eligible primes in every case, so the matching cannot exist. This bound is for optional holes, not the background cover or the conditional Dickson primality conclusion.
