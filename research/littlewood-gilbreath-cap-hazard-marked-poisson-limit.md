# The next forbidden cap residues have a marked Poisson limit

The [exact one-step hazard](https://github.com/eliottcassidy2000/math/blob/5f3aaf38c9d9ae2a8b12c8fc48b9fcbdadb175c5/research/erdos-gilbreath-cap-one-step-hazard-pi-squared-24.md) prices one deeper top-height template. It also yields the **remaining lifetime and the identity of the first blocking prime** for caps already passing a depth in the interior of a dyadic block.

Let x run through powers of two and let n/x tend to u in (1,2). Choose a cap H from the natural CRT distribution on multiples of 3 conditioned on D(H)>=n, where D is the largest all-prime-admissible top-height depth. Let J=D(H)+1-n be the first additional depth that fails. Let Q be the prime causing that failure when it is unique. Then
```
J/log x  =>  Exp(rate (1/2) log(u/(2-u))).
```
The failure is asymptotically unique on this time scale. Independently of that exponential time, Q/x converges to a mark on [1,u] with density
```
2 / [log(u/(2-u)) (2v-u)]  dv .
```
Equivalently log((2Q/x-u)/(2-u))/log(u/(2-u)) tends to a uniform variable independent of the first-failure time. The claim concerns formal cap residues, not consecutive-prime lifetimes. It is an interior-phase result; it does not cross the dyadic cliff or assert a short-interval law at either edge.

## The independent marked process

For fixed x and a finite time horizon, use the uniform distribution on residues modulo the product of the relevant odd primes, with the forced 3-class. Conditioning on D>=n imposes a separate allowed residue set at every prime, so the cap residues are still independent from prime to prime. The exact [one-defect CRT product](https://github.com/eliottcassidy2000/abstract-structures/blob/dc62691d70430092698d6cd99a1936b050724576/abstract-concepts/gilbreath-top-height-cap-density-dyadic-jumps.md) says that an already-active prime x+1<q<=n+1 has a=2q-2-n allowed residues (including zero). At each subsequent depth step, exactly one of those residues is removed. Over any fixed time interval (s,t] scaled by log x, the number removed is (t-s)log x+O(1), uniformly over these primes. None exhausts its classes at this interior phase, because a is bounded below by a positive multiple of x. Each prime therefore marks at most one removal time, and its probability of doing so in the interval is
```
((t-s)log x+O(1))/(2q-2-n).
```
The O(log x) newly entering candidate primes over this horizon each remove at most O(log x) out of a number of classes of order x, so their total contribution vanishes. Previously forced primes cannot fail before the cliff.

For a mark interval (v_0,v_1] contained in [1,u], the prime number theorem and partial summation give the limit of the sum of these probabilities:
```
(t-s) integral(v_0 to v_1) dv/(2v-u).
```
Prime-count errors from endpoints moving with n/x tend to zero as well, since the kernel is bounded on the interval for fixed u. The largest individual probability is O(log x/x). For any fixed collection of disjoint time/mark rectangles, expand the product of the primes' probability generating functions. The sum of squares of the single-prime probabilities tends to zero, so the counts converge jointly to independent Poisson counts with precisely these means. This proves the marked process with intensity dt dv/(2v-u). Its finite-time law gives the exponential waiting time and normalized prime intensity above. Possible same-depth ties on the original grid vanish: on O(log x) ticks the total probability of a tie is O(1/log x), by summing the squared total single-tick hazard. The limiting waiting law is tight since its exponential survival can be made arbitrarily small by increasing the fixed scaled horizon.

This makes explicit what is independent: the contributions of the residue conditions after conditioning on survival to depth n. It does not treat successive hazards for a single prime as independent, and it is not a model of actual prime adjacency.
