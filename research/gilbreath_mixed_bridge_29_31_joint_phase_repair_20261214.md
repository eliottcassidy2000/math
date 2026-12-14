# The next two wheel primes raise the mixed bridge threshold from 36 to 40

Extend [Hadamard’s ten-template bridge](https://github.com/eliottcassidy2000/math/commit/a21453740856442d94831a669315309344800556) and [four-occurrence packing at cap 36](https://github.com/eliottcassidy2000/abstract-structures/commit/7cb2e6a664852c7d78bbbedd790a1e4fad339d15). Keep exactly the same ten marked depth-37 templates, in his order numbered 0–9. Then:

- **Wheel through 29:** at physical cap 36, the strip capacity drops from four to **two**, sharply. There are only two directed template-phase bridges; neither can be followed by the other or by itself.
- **Wheel through 31:** the exact least physical cap allowing even one bridge is **40**, versus 36 through 23 and through 29. Thus in a genuine consecutive-prime strip above 31 with all gaps at most 38, at most one of the ten marked templates can occur. The bridge attaining 40 is wheel-admissible, not a claimed prime realization.

## Keep the two deleted sites on the same phase register

Work in integer half-coordinates, base wheel modulus M=111,546,435. A base arc between marks is the interval from the first template’s last coordinate e to the next start y, both absolute base representatives. A lift of the whole arc adds kM. For extra prime p write h=kM mod p, so the site x is deleted exactly when x+h=0 mod p. Also enforce this single choice of h on **both marked words**. Any longer lift of the second template by M traverses a full base period, which cannot satisfy half-cap 18 or 19 (it contains a base 20-gap). Thus those target caps only require the first possible positive connector per ordered pair, with overlaps and abutments already excluded.

For one extra prime 29 or 31, consecutive base-wheel units cannot both be deleted: their distance is at most 20. Therefore surviving gaps are exactly base gaps or sums of two base gaps across a single deletion. To check cap C=18 or 19, mark each interior base-wheel unit whose left and right gaps sum to more than C. Its phase is forbidden for the extra prime. This recovers necessary and sufficient single-prime phases without walking the full enlarged period. With **both** extra primes the marked deletions need not remain separated.

For cap 19, the constraints treating primes 29 and 31 singly leave exactly the following two base bridges; each has a unique phase for each extra prime. At cap 18, wheel 29 alone leaves exactly these same two bridges, with the same phases for 29.

| Templates | Start x | Next start y | h29 | h31 | Four consecutive base-wheel units in a blocking subarc |
|:---|---:|---:|---:|---:|:---|
|2→9|105795748|108115454|5|6|106306208, 106306217, 106306223, 106306229|
|7→5|3430871|5750579|1|22|5240206, 5240212, 5240218, 5240227|

In each line the endpoints survive both primes, and the two interior sites are deleted by *different* primes. The new gap is 21 in half-coordinates. Separate single-prime tests miss it because only one of those two units is deleted at a time. This is an exact mixed direction retained by the shared cut.

For the cap-40 upper witness choose 2→8 instead, with the first line’s base x,y but h29=24 and h31=6. These phases are simultaneously realized by k=808. Both marked templates pass both added prime tests; visiting every surviving wheel site between them gives maximum half-gap 20. Monotonicity under deleting available sites proves no choice of intermediate sites can improve a given arc’s largest gap. [Standalone replay](../04-computation/gilbreath_mixed_bridge_29_31_joint_phase_repair_20261214.js) checks all the phase exclusions and the literal cap-40 witness in a single base-wheel scan.

Connections used to choose the register: the archive’s [nonsplit Petersen–dodecahedron seam](https://github.com/eliottcassidy2000/math/commit/456a1a7506761b077a1d72d085c50a8c86957707) warns against separating mixed directions; the [affine transvection horn](https://github.com/eliottcassidy2000/math/commit/df66f58704159ba3eb06bac931cfa1840fc2f320) keeps endpoint phase addresses; and Shannon’s [Catalan defect cores](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-rounding-bounded-physical-defect-cores.md) suggest removing all interior detail except the small local obstruction. Here that obstruction is two adjacent unit deletions of distinct colors.
