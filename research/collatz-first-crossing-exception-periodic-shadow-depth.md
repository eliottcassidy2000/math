# An exact rupture depth for periodic shadows at the first coefficient crossing

Use the [affine exception at a first coefficient crossing](https://github.com/eliottcassidy2000/math/blob/06de830b321191efa362cbce5ce4a11ff5d52c87/research/collatz-split-compactification-survivor-boundary.md). Let w have length j>0 and a odd steps, and write its affine map as F(x)=(A x+c)/2^j, A=3^a. For any positive integer seed n, the exact number of initial repetitions of w is
```
floor(v₂((2^j−A)n−c)/j),
```
with infinity for a zero argument. More generally the first disagreement with the infinite periodic tape is exactly at depth v₂((2^j−A)n−c), counting the common prefix bits. This works for expanding words too.

Proof: set D=2^j−A, which is odd, and x*=c/D in Z₂. The congruence F(x*)=x* implies that x* lies in the unique cylinder for w: the affine numerator is divisible by 2^j, and the coefficient A is a unit. Hence x* realizes w indefinitely. Two 2-adic seeds have a common parity prefix of length L precisely when they coincide modulo 2^L (the parity conjugacy is an isometry for the prefix metric). Their separation here is v₂(Dn−c), since D is odd. In particular an ambient conjugacy can be faithful to the dynamics and still hide this mark if it forgets the actual integer residue.

If w is a first-coefficient-drop tape and n is a positive exception, write k=T^j(n)−n≥0. The exact common-prefix depth becomes
```
j+v₂(k)       if k>0;
infinity       if k=0.
```
The existing inequality k<a/3 gives v₂(k)≤floor(log₂(floor((a−1)/3))) whenever a positive k is possible. Since a≤j, this is always <j. Thus **a noncyclic first-crossing exception cannot execute its first-crossing tape twice**; it must peel away less than logarithmically many steps into the attempted second copy. This is a bound on the first departure from a prescribed shadow, not on the time to actual first drop. If k=0 the seed is already on a positive cycle; the result makes no claim about existence of a nontrivial one.

For the negative periodic point −5 the same common-prefix claim specializes to depth v₂(n+5) for (110)^∞, since D=8−9=−1 and c=5. For n=3 and n=11 the shadow lengths are 3 and 4; the first disagreements force different continuations despite sharing the same underlying periodic carrier. This extends the [marked-height/horned-sphere comparison](https://github.com/eliottcassidy2000/math/blob/2c3e5c37b5812adf18001bb3223dc24ccd6940a6/research/collatz-horned-towers-marked-height-descent.md). It does not identify this departure depth with the 31/32 Pell join threshold.
