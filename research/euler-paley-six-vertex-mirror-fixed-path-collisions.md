# Exact mirror-fixed counts do not repair the anonymous Paley path collisions

For a centered Paley support A=-A over p≡3 mod 4, reflection is an anti-automorphism. It defines an involution on directed Hamiltonian paths by reversing their order and negating all vertices. The [six-vertex histogram collisions](https://github.com/eliottcassidy2000/math/blob/204a799e0c2ada739602187962ea898127d5f3b4/research/hadamard-paley-anonymous-histogram-hamilton-path-collisions.md) persist even if the exact number of paths fixed by this natural mirror is retained. In the square-arc convention:
```
p    opposite pairs   paths   mirror-fixed   3,4,5,6 cycles
11   ±{1,2,3}          29         7           6,6,6,2
11   ±{1,2,4}          29         7           6,7,4,3
19   ±{1,2,3}          33         7           6,7,6,4
19   ±{1,2,4}          29         7           6,7,4,3
```
At each fixed p the two anonymous histograms match. At p=19 exactly the same number of fixed paths accompanies 13 versus 11 nonfixed mirror pairs; even the count of paths whose endpoint pair matches under the mirror is identical, 7 on either support. At p=11 even fixing the total and the mirror-fixed count leaves different odd-cycle counts.

A short independent mirror count avoids all six-vertex permutations. Write an ordered transversal (x,y,z) of the three opposite pairs: choose one representative from each and order the three. The unique potential fixed path is (x,y,z,−z,−y,−x). By anti-automorphism it is valid iff x→y, y→z and z→−z. Testing the 48 transversals gives the four 7's above; there is no additional factor for reversal. More generally the same test on ordered transversals of any even centered support is exact. For odd centered supports include 0 in the middle and substitute the seam test z→0, which also implies 0→−z. The nonfixed counts in the table were independently recomputed by enumerating paths, and directed cycles by dividing their rooted counts by length.

This identifies the missing information in the [marked observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): the named antipodal involution supplies a useful parity witness, but its fixed points don't account for the orbit count. It is a finite obstruction to a Chan–Pak compression, not an obstruction to the conjecture.