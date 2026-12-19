# One repeated gap admitting both signs forces a larger primorial

Apply [the two-arc test](hadamard-gilbreath-saturated-impulse-exact-two-arc-wheel.md) to the same ordinary half-gap a>q and both exceptional changes +q and −q. Here L≥4 is a power of two, and the positive prime tuple has 2L marked sites. The two templates may use different translating anchors.

For each odd prime p≤L require p|a. For L<p≤2L with p|q again require p|a. For L<p≤2L with p∤q, the exact count of residue classes of a allowing *both* signs is

    1 + max(0,3p−4L−1).

Indeed a=0 mod p always works. For a≠0 set u=q/a mod p in {1,…,p−1} and m=2L−p. The two-arc test rejects the positive sign iff u≥p−m, and rejects the negative sign iff u≤m. Thus the permitted nonzero phases are exactly m+1 through p−m−1. This gives the formula since inversion is a bijection. At p>2L neither sign imposes any condition; at 2 both tuples have even offsets. The finite local conditions are sufficient for tuple admissibility, and their residue-density factors multiply by CRT. They do not prove prime realization.

In particular the odd primorial through (4L+1)/3 divides every jointly admissible a, regardless of the sign-specific minima. The new interval L<p≤(4L+1)/3 is not just a worse density: all its primes are forced factors. Both signs separately can avoid those divisibilities, so the shared repeated gap truly imposes extra arithmetic information.

Example L=8, q=2. In addition to 3,5,7, p=11 forces extra divisibility because 3·11−4·8−1=0 actually gives only the zero class; so 11 is forced as well. At a=1155, the phase is 12 modulo 13 and fails. The next multiple, a=2310, gives phase 6 modulo 13, in the allowable interval [4,9]. Thus 2310 is the exact first common half-gap, while the separate minima are 105 and 630.
