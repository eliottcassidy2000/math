# The known period-16 height-two class has exact ceiling 55 sites

The [period-16 witness](https://github.com/eliottcassidy2000/math/blob/44a95311fc92e94abd9703ba092b2557a26892f9/research/cauchy-gilbreath-cap-six-period16-all-prime-admissible-depth53.md) uses half-gap mask 0001000101000100. Allow every cyclic phase of that mask and every permitted skip, not just one-gap extensions of the witness. Then the wheel through 19 already allows **at most 55 sites**. At that ceiling:
- 180 distinct oriented words pass the wheel through 19.
- 24 fail at 23; the other 156 pass every prime.
- Exactly 100 of those 156 give height two at depth 53. There are 50 reversal pairs: 20 of span 426 and 30 of span 434. The other 56 have apex zero.

One height-two witness at span 434 is `465424243242343264326664564632364632424654621654245646`. There is no 56-site template in this *particular* mask class. This is not an upper bound for other primitive period-16 masks, arbitrary parity, or actual uncapped Gilbreath cones.

## Exact finite algorithm

Use the [dominating-list wheel construction](https://github.com/eliottcassidy2000/math/blob/ee7d057846de3286a52ba4eb23867eb5f3fc3ef1/research/nemenyi-gilbreath-cap-six-universal-prime-run-length-165.md) with floor 55, starting modulo 30030. Cut the sorted odd reduced residues at every gap above 12. The crossing-zero component contains only the two points −1,1 and cannot matter. For a list of surviving sites w, make a directed edge i→j exactly when 0<w_j−w_i≤12. Its label is ((w_j−w_i)/2) mod 2. There is no insistence that i,j be consecutive in the wheel list.

Let D(i,k) be maximum site count from i when the next gap is required to have mask index k. Reverse iteration on the acyclic edge list gives
```
D(i,k)=max(1, 1+D(j,k+1 mod 16) over matching edges i→j).
```
Discard a component whenever its maximal D is below 55; every later wheel lift deletes vertices, so a discarded component cannot recover. Add primes 17 and 19 by deleting each possible missing residue and cutting again at gaps above 12. As usual a list already missing a residue can dominate all its sublists. Normalize each retained list by subtracting its first entry, and deduplicate. The exact states are
```
last prime     retained normalized components     maximum D
13             14                                 70
17             10                                 67
19             16                                 55
```
Through 19, enumerate all paths of 55 sites, starting at every phase and site with D≥55. On each step keep only edges with the matching parity and with 1 plus the remaining available length enough to reach 55. Deduplicate by the 54-letter half-gap word. Check cumulative ordinary offsets modulo 23,29,31,37,41,43,47,53 (primes above 55 cannot be covered). Then directly iterate the integer absolute differences. Reversal is included because reversing the mask is a rotation of the same mask. This gives the exact counts above, not a random search of local perturbations.

The [13-check parity filter](https://github.com/eliottcassidy2000/math/blob/3e99e73a75ff3c15759906194b205ce0774c0735/research/weil-gilbreath-cap-six-height-two-exact-thirteen-parity-checks.md) constrains general 64-period shadows. In this one 16-periodic class the parity automatically dies before the ternary height cutoff. The finite obstruction to extending the class comes from the prime-wheel path, whereas the split 100/156 at the ceiling needs the integer apex. Actual consecutive realizations of admissible witnesses are still conditional on prime tuples with composite guards.
