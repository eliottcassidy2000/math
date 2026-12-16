# One bad prime report on the 37643 digit

On the sharp-32 Pell family, fix a compatible branch, rung and earlier coarse board. Read the unshifted seed address modulo each named prime at most once. Four readings at primes **225859, 752861, 2032721, 3162011** correct one arbitrary wrong report. Four are necessary at this cutoff, and no number of distinct prime reads below 3162011 suffices, even with feedback.

## Upper bound

For two different exponent residues e,e' modulo 37643 to report the same square address, their sum must equal the reflecting center. The centers at the three folded primes above are respectively **30179, 16529, 13093**. The first two were calculated in the [two-reflection relay](https://github.com/eliottcassidy2000/math/blob/a5e94f4642dcb04c3d2109b3bbff05b830e4d082/research/ramanujan-collatz-pell-two-reflections-and-37643-relay.md). For the third, at q=2032721, with ρ=(7−2√6)/5 and U=5+2√6, exact modular powering gives (U^54)^13093=ρ^54. Here the order of U is 54·37643, so projection retains the digit and erases the two possible common signs. The [last prime](https://github.com/eliottcassidy2000/math/blob/ed2bca288b2be22e970054c29a30d5e37f955153/research/collatz-pell-relays-37643-3162011-reflection-test.md) has no reflection. Thus two different digits can agree in at most one report, even with different nuisance phases. Intersect by voting: the true digit belongs to at least three of the four compatibility lists, and any other digit belongs to at most two.

## Lower bounds including feedback

Below 3162011, the [prime-order scan](https://github.com/eliottcassidy2000/math/blob/e301e65595b611357f79c1b27802dcd5fca1271c/research/collatz-pell-next-37643-relay-three-smaller-clocks-fold.md) leaves only the three folded primes with a factor 37643 in their period. Fix one admissible prime-to-37643 exponent phase for every available prime. The digit remains free by CRT. Choose two digits reflected at 225859, whose order is just 2·37643: its reflection persists for every choice of the already-fixed parity. The full report vectors differ in at most two places, so the same corrupted vector is within one error of both. Feedback cannot recover a digit from such a vector.

At the cutoff, suppose a strategy has just three queries:

- First read folded: choose a reply genuine for two digits. At the second query give a truthful reply for one of the two seeds. At the third give the truthful reply of the seed which may already have spent its lie. The other seed still has one lie available.
- First read unfolded: give a truthful value for a digit away from all three reflection midpoints. If the second query is folded, choose the different reflected digit with the same truthful second reply on the fixed coarse board. Its first reply is counted as false. If the second period is coprime to 37643 instead, choose any different digit with the same second phase by CRT. In either case the third answer can be truthful for the alternative seed, and false at most once for the original seed.
- First period coprime to 37643: fix its truthful phase, leaving multiple possible digits. With only two queries left answer one truthfully for each of any two such seeds. Each seed uses at most one lie on the common transcript.

In the unfolded-first case the first honest report is only required for the original seed; it places no nuisance constraint on the alternative's spent lie. The fixed coarse board already admits each reflected partner used in the argument. Every retained seed class has arbitrarily large actual representatives. This is a physical-read result for the two marked joins, not a general descent certificate.
