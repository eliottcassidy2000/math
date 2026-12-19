# The saturated impulse wheel with both marks retained

[Hadamard's wheel](https://github.com/eliottcassidy2000/math/blob/1e33533da3131b2b90bfd1bfd9944c1278d01ed0/research/hadamard-gilbreath-saturated-impulse-exact-two-arc-wheel.md) counts possible repeated half-gaps a for a saturated run of length L with a signed central exception e. A possible gap a does not necessarily leave many start phases. Counting both variables gives a different density.

For an odd prime p, let N be the number of pairs (a,t) in F_p² for which all of the 2L entries t+2ia+2e·1_{i≥L}, 0≤i<2L, are nonzero. If p∤e, the exact count is
```
p ≤ L:      N = p−2
p > L:      N = (p−L)^2 + 2L−2 − max(0,2L−p).
```
If p|e, it is N=(p−1)(1+max(0,p−2L)) at every p.

For p≤L a nonzero slope covers all phases in one arm; a=0 contributes p−2 or p−1, respectively. For p|e all the consecutive slopes contribute one interval of residues after rescaling by any nonzero a. For p>L and p∤e, think instead of two pencils of L forbidden lines in the (a,t) plane. Each pencil has L(p−1)+1 points. A pair of lines from opposite pencils intersects unless the slopes agree mod p. There are exactly max(0,2L−p) such parallel pairs (difference of indices p), and every crossing has a≠0, so none repeats. Subtract the union size from p². Direct finite replay covered 288 (L,p,e) instances, including both signs and p|e.

For L<p≤2L with p∤e, the joint mass divides into (p−L)^2 pairs with a≠0 and p−2 pairs with a=0. The zero slope therefore carries more than half the successful pairs precisely when (p−L)^2<p−2, despite being just one of the 2(p−L) allowed gap residues. At L=8 and p=11 it carries exactly half. This is the two-mark version of the [named partner versus quotient clock](https://github.com/eliottcassidy2000/abstract-structures/blob/3831eef45f3963e1289a46cc123e88195da3f806/research/riemann-cyclic-interval-corner-intersection-gram.md): the count of allowed first coordinates does not predict the count of allowed pairs. CRT multiplies the joint counts over a finite wheel. The count still treats only modular admissibility, not the distribution of primes.

**Conditional actual consecutiveness.** Fix one admissible integer a with positive gaps. Dickson's prime-tuple conjecture then implies infinitely many consecutive blocks with those offsets, not just blocks with named primes and possible interlopers. For every unnamed offset t inside the span, choose a distinct auxiliary prime exceeding the span and force the number at t to be divisible by it, using CRT. No named site is lost at an auxiliary prime. On the resulting progression the named linear forms are admissible: each auxiliary prime sees fixed nonzero values, and at every other prime the progression coefficient is invertible and the original offset word is admissible. Dickson applied to these forms gives infinitely many starts, and the unnamed numbers are composite once the starts exceed the auxiliary primes. This last conclusion is conditional; the joint count is unconditional.
