# A local macro return can force the neutral Collatz starting receipt

This answers the reverse direction of the [variable-clock decoder](https://github.com/eliottcassidy2000/math/blob/68433217843300199338f1d6d2db2785abc56552/research/collatz-slope-one-variable-clock-centroid-without-duration.md). Use its explicit ternary cores with 0,2,4 breaks, slope q=243/2048, and the growing modulus Q=(2048^ell−243^ell)/1805 with ell prime to 95. A completed macro is a core of symbol i∈{0,1,2} followed by enough neutral cores to make its length a positive multiple h·ell. In the fixed-point coordinate z=x−s·601/1805 the macro is
```
z -> a^h (z+u i),     a=q^ell=1−Qκ,
```
where u,κ are units modulo Q. This is a named family; a general Collatz return need not use it.

## A shallow return already forces a neutral word

For any number of completed macros, their displacement modulo Q is u times the sum S of symbol indices. If the run is shorter than Q/2 macros (or merely S<Q), a return to the same residue modulo Q therefore implies **S=0 and every macro neutral**. No starting receipt or known individual length is needed for this implication. The nonnegative symbol counts and the strict bound prevent wraparound; a signed or unrestricted alphabet would not give the same conclusion.

## A deep return then imposes the starting height

Suppose the now-neutral completed run has total length H in units of ell (possibly unreported). For any p|Q, p is odd, κ is a p-adic unit, and the elementary odd-prime lifting identity gives
```
v_p(a^H−1)=v_p(Q)+v_p(H).
```
Hence a return mod Q^(d+1) is equivalent, after the mod-Q neutrality test, to the entire collection of requirements
```
v_p(x−s·601/1805) >= max(0, d·v_p(Q) − v_p(H))     for every p|Q.
```
In particular if gcd(H,Q)=1, it forces the starting receipt **x=s·601/1805 mod Q^d**. If H was not supplied but is bounded above by M, the same inequalities force a modulus D dividing Q^d with D>=Q^d/H>=Q^d/M: multiply over primes and note that the effective lost factor divides H. Because 1805 is prime to Q and the rational center is not a positive integer on either rail,
```
x >= (Q^d/M − 601)/1805.
```
With a known unit H the sharper denominator-free bound uses Q^d directly. These bounds use the very same starting integer, rather than selecting a convenient CRT representative after reading the endpoint.

Several named shallow-neutral runs from the same residue can share the cost. At p, only the smallest v_p(H_j) among their total lengths matters for the forced center at a fixed depth. In particular if gcd(Q,H_1,...,H_r)=1, the combined deep returns impose all of Q^d, even if each individual duration loses some prime-power precision. The same holds for serial runs whose starting residues modulo Q^(d+1) agree by the preceding return. No assumption of independent CRT gains is used.

This is an automatic centering mechanism and an explicit fixed-seed obstruction for **named short macros** with deep returns. It is not a proof that a Collatz orbit must supply, or avoid, a compatible family of such macros at growing depth.
