# The two signs cannot share a starting phase at 3

[Euler's shared-gap wheel](https://github.com/eliottcassidy2000/math/blob/f0d5324d8481d20fd4d5bd8abaef16315f70c28e/research/euler-gilbreath-both-signs-two-arc-primorial.md) permits the +q and −q arms at the same repeated half-gap a, with separately chosen starts. Requiring the starts to coincide introduces a strict extra obstruction: if 3∤q and L≥3, the same start is impossible already mod 3. In fact, the common first arm forces 3|a. The shared left arm and two signed right arms then forbid t=0, t=−2q, and t=2q, exhausting F₃. For q=2 the plus start must be 1 mod 3 and the minus start 2 mod 3. This obstruction holds for actual prime sites above 3, independently of the large wheel. It is not a claim that different starts cannot share a gap.

## The exact common-phase test at L<p≤2L

Assume p is odd, and p∤aq. Divide by 2a and let z be the representative of ±q/a in [1,(p−1)/2]. The phases to avoid are the union of three length-L cyclic arcs at 0, L+z, and L−z. Set h=p−L. A phase outside the first arc is L+u for 0≤u<h. Avoiding the plus arc requires u<z and u≥z−h. Avoiding the minus arc requires u≥L−z, since u+z<p. And L−z>z−h here. Thus the number of common phases for this a is exactly
```
max(0, min(h,z) + z − L).
```
The first possible z is max(2L−p+1, floor(L/2)+1). This is stronger than allowing a different phase for each sign, which just requires z≥2L−p+1. When a=0 the count is p−3 if p∤q and p−1 otherwise. When p∤a and p|q in this prime range there is no common phase, since the two original arms concatenate without a shift.

For L=8 and q=2, the wheel excluding 3 first allows a common phase everywhere with a=12,705, versus a=2,310 when the signs may choose independent phases at every prime. Replays give a=45 and 111,546,435 at L=4,16 respectively (still excluding exactly p=3 from the joint-phase test). To reproduce, enumerate a as multiples of the odd primorial through L; for each prime L<p≤3L, form the set of all residues ia (0≤i<L) and ia±q (L≤i<2L) and require its cardinality to be <p. Primes larger than 3L are automatic from the size of the set. At primes 5≤p≤L the primorial already suffices. This identifies the least wheel-admissible half-gap on this modified test, not a least genuine prime block. The CRT can preserve a common phase at all primes in the finite wheel other than 3 while choosing distinct starts mod 3.

The structure is the same distinction as in [the joint gap–start count](https://github.com/eliottcassidy2000/math/blob/161ea00f177e7bae4f3ddbcb6e4718ccf9ec4e0b/research/riemann-gilbreath-saturated-impulse-joint-wheel.md): first-coordinate agreement does not determine fiber compatibility. Here the two nonempty fibers over the same gap can be disjoint.
