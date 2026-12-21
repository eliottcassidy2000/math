# The first mixed-prime triangles in the marked Selfridge cover

The standard seven-prime cover of 78557 is recorded in [Verifying Sierpiński and Riesel Numbers in ACL2](https://cgi.cse.unsw.edu.au/~eptcs/paper.cgi?ACL22011.2.pdf). Keep every divisor witness, not just the first listed witness, and initially restrict to primes whose order of 2 divides 36. There are precisely eight such primes, since 2^36−1=3³·5·7·13·19·37·73·109. The modular checks are:

```
 prime       3  5  7  13  19  37  73  109
 order       2  4  3  12  18  36   9   36
 residue     0  1  1  11  15  27   3   31
```

A face in the *marked cover nerve* is a set of primes jointly dividing 78557·2^e+1 for some exponent e. The congruence form lets a triangle stand for a real triple intersection, not just an analogy: generalized CRT makes pairwise compatibility sufficient for all intersections, so the nerve is flag. There are 22 singly covered and 14 doubly covered residues modulo 36; none has three witnesses. The six marked edge types, with numbers of occurrences, are (3,7):6, (5,7):3, (3,73):2, (5,73):1, (5,19):1, (7,109):1. In particular 109 is a genuine new witness at residue 31, but does not replace any essential member of the original seven at this scale.

Add the prime 47. Its doubling order is 23 and it divides precisely on e≡12 mod23. Since gcd(23,36)=1, CRT makes its witness set independent of every old residue. The cover nerve becomes the cone at 47: each of the six old edges lifts to a genuine triangle with 47, and there are no other triangles. Over 828 phases there are 484 single, 330 double, and 14 triple witnesses; the 14 triple phases are the unique CRT lifts of the old 14 overlap phases. This preserves the exact old overlap ledger rather than replacing it by an aggregate. In general, adjoining a witness whose period is coprime to an entire old period cones the nerve, and is a direct tensor product of incidence columns before forgetting names.

This is a concrete bridge from the announced arbitrary correlation graphs of [Andiles](https://hexagonmath.org/pdf/2612.04686v1) to a finite *forced* correlation graph: the Helson manuscript constructs mixed prime-sum behavior by assigning prime phases; here the phases are fixed by 78557, and CRT forces the triangles exactly. It also separates [the local-to-global reflection diagrams](https://hexagonmath.org/pdf/2612.02866v1) and [the Angry Bird trivalent state sums](https://hexagonmath.org/pdf/2612.03566v1) from what is actually used: in this covering case the local state is a residue class and all pairwise gluing tests are sufficient by CRT. No claim about those manuscripts' headline results, about independent primes dividing every term, or about minimality of 78557 follows.
