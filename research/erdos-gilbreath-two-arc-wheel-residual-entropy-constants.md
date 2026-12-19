# The saturated two-arm wheel has two residual entropy constants

Let L be the number of prime positions on each arm of the saturated impulse template, with repeated half-gap a and exceptional signed change e=+q or -q, for a fixed positive integer q. The two arms contain the offsets 0,a,...,(L-1)a and La+e,...,(2L-1)a+e, after removing the inessential factor 2. Take L>q. A gap passes a sign's wheel if some starting residue survives at each odd prime. For the two-sign test the gap is shared, but starting residues can differ. For p>2L the test is automatic, and at 2 the original offsets have a common parity, so one can always take an odd start. A finite CRT makes these exact densities on the gap coordinate; nothing here asserts that the remaining starts give prime tuples.

Write P_odd(t) for the product of odd primes <=t, and D_+(L), D_±(L) for the densities passing one particular sign or both signs. Then
```
log[D_+(L) P_odd(L)]
  = -(log 2 + o(1)) L/log L,
log[D_±(L) P_odd((4L+1)/3)]
  = -( (4/3) log(3/2) + o(1)) L/log L.
```
The constants apply to all integer L tending to infinity and hence in particular to the saturated binary subsequence. Both exclude exponentially many residue classes even *after* the exact forced primorial is removed.

## Exact factors

For odd p<=L, the first arm covers all residues if a is a unit and the template has at most two residues if a=0. Thus the factor is 1/p. For L<p<=2L, q is a unit. If a is a unit then scale by its inverse, so there are two length-L arcs, the second starting at L+e/a. As in [Euler's two-sign wheel](https://github.com/eliottcassidy2000/math/blob/f0d5324d8481d20fd4d5bd8abaef16315f70c28e/research/euler-gilbreath-both-signs-two-arc-primorial.md), with m=2L-p, coverage fails the test precisely for e/a in {-m,...,0}. The residue 0 is not attainable for e/a, so the one-sign test rejects m gap residues and allows p-m inclusive of a=0. For both signs the forbidden unit ratios are the union of {1,...,m} and {-m,...,-1}, of size min(2m,p-1). The factor is max(1,p-2m)/p, again including a=0. This proves the exact products
```
D_+(L) P_odd(L)          = product_{L<p<=2L} (2p-2L)/p,
D_±(L) P_odd((4L+1)/3)   = product_{(4L+1)/3<p<=2L} (3p-4L)/p.
```
This is gap projection rather than weighting by how many starting phases remain, as in [Riemann's joint count](https://github.com/eliottcassidy2000/math/blob/161ea00f177e7bae4f3ddbcb6e4718ccf9ec4e0b/research/riemann-gilbreath-saturated-impulse-joint-wheel.md).

## Evaluation of the logarithms

The profile is f(x)=log(d(x-c)/x), with (d,c)=(2,1) or (3,4/3). Away from c, the prime number theorem gives convergence of the log-product divided by L/log L to the integral of f. For the logarithmic endpoint, the at most O(sqrt(L)) integers within sqrt(L) of cL contribute O(sqrt(L) log L) in absolute value (every included factor has numerator at least 1). On the remaining strips of size and distance h comparable to 2^-j εL up to εL, the [Brun–Titchmarsh short-interval upper bound](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) gives O(h/log L) primes since h is bounded below by a constant times sqrt(L). Each log factor there is O(1+|log ε|+j). Summing gives O(ε(1+|log ε|) L/log L). So the integral extends to c. The shift by 1/3 in the second endpoint costs at most O(log L) and causes no change to the integral.

The integral from 1 to 2 of log(2(x-1)/x) is -log 2. The integral from 4/3 to 2 of log((3x-4)/x) is -(4/3)log(3/2); both follow from the primitive y log y - y. For example, the normalized log-products at L=1048576 are approximately -0.683618 and -0.525480, against limits -0.693147 and -0.540620. The primary comparison uses exact primorials rather than replacing their logs by leading PNT asymptotics.

This gives an all-depth estimate of the scarcity of admissible wheel parameters, not a bound on whether the wheel survivors ever occur among consecutive primes.
