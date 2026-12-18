# Two exact moments: the sharp named residue repair on each strict Gilbreath tape

This strengthens the [modular-moment named-slot rule](https://github.com/eliottcassidy2000/abstract-structures/blob/e61103e0592987103baff03039d7872dfa436209/abstract-concepts/gilbreath-modular-moments-exact-named-slot-budget.md) and the [integer all-width parity examples](https://github.com/eliottcassidy2000/math/blob/37458afaa5bcc1012d91b525416cbaea52670f47/research/weil-gilbreath-width-seven-moments-and-parity-widths.md). Keep the first **two exact integer** power sums, every comparison sign, the endpoint gaps and span, and any fixed set of individually named slots. For **every** realizable strict sign tape and **every** output modulus m≥2, the exact criterion for named **integer** reads is:

* If at most two offsets remain unread, the two moments recover them.
* With three or more unread offsets, the apex mod m is recoverable universally on that sign tape **if and only if their apex coefficients are constant modulo m**.

Consequently for n free slots the least fixed number of named residues, when using the moment repair for two remaining slots, is
```
min(n−largest coefficient-class size mod m, max(n−2,0))
```
if the named slots are read exactly, or if their exact contributions to both moments are otherwise known.

For named **residue-only** reads and n≥3, the exact criterion is instead that the unread coefficients be constant modulo m, even with just two unread offsets. The minimum budget is n−largest coefficient-class size. For n≤2 no named read is needed, since all free offsets can be found from the exact moments.

## Necessity inside any prescribed sign tape

Take any two unread positions whose apex coefficients differ modulo m and a third free position. For exact named reads the third must also be unread; for residue-only reads it may already be read. Their locations can be arbitrary. Write their sorted values in a strict positive real member H of the desired sign tape as h_1<h_2<h_3. The exact pinned values may be chosen as part of the template; they will agree between the two inputs.

The vector
```
(h_3−h_2, h_1−h_3, h_2−h_1)
```
has dot product zero with the triple, has positive outer coordinates and negative middle coordinate, and sums to zero. Approximate its direction by a primitive integer vector δ with the same sign pattern. In addition require δ mod m to be (+q,−q,0) in the two designated positions and the third position, with the orientation chosen so one designated outer position carries +q. Choose that outer entry to be a large prime q not dividing m. Choose the other positive outer entry within 2m of the desired scaled value, with the prescribed residue mod m and not divisible by q; two consecutive members of its residue class cannot both be divisible by q. The middle entry is minus the sum of the two outer entries. Thus gcd(δ)=1 and the directions approach the desired real direction. The difference in the target apex is q times the difference of the two chosen coefficients, nonzero mod m.

Extend δ by zeros at every other position, including the pins. For sufficiently close approximation the hyperplane δ·x=0 meets the open strict sign cone: adjust the middle of the indicated triple slightly, leaving the other offsets alone. Take a rational point in this intersection and multiply to obtain a positive increasing integral template h in the same cone. Since Σδ_i=0, the number −Σδ_i²/2 is an integer. Primitivity supplies an integer vector v supported on the three unread positions with δ·v=−Σδ_i²/2. Compare
```
x=Lh+v,        x'=x+δ
```
for a sufficiently large positive integer L. Both have the prescribed strict tape, since all signs at h are strict and the additions are fixed. They share all exact reads if the three positions are unread. They share all residue-only reads even when the third position is read, since its change is divisible by m. In either case,
```
Σ(x'_i−x_i)=0,       Σ((x'_i)²−x_i²)=2δ·x+Σδ_i²=0.
```
The tape fixes the integral linear form for the apex, so the residue difference is the specified nonzero value. This proves necessity for every strict tape, not just in one example.

## Sufficiency and parity consequence

If at most two coordinates are unread and the named ones are known exactly, subtract the known contributions. The exact sum and square sum give the two remaining roots, and order determines their positions. If the unread coefficients share one residue, the first moment modulo m already suffices after subtracting the named contributions modulo m. These arguments give the two distinct minimum budgets. They make no claim about adaptive querying.

For parity the coefficients are the Lucas mask binom(w,i) mod 2. Let s denote the selected free positions. In all mixed cases n=w−3≥3 and min(s,n−s)≤n−2, so the sharp fixed budget remains **min(s,n−s)** even after retaining two exact moments, and even when the named reads give only parity. With no reads the exceptional widths remain the powers of two and their immediate neighbors. Odd scaling preserves the differing parity and can absorb any prescribed odd wheel. To get joint prime admissibility for the doubled offset sets, scale by an odd multiple of all odd primes up to twice the number of sites, and separate the two origins by an even multiple of that scale. This gives admissible templates, not an actual prime realization. A genuine width-six instance without the extra wheel constraints is [the consecutive-prime collision](https://github.com/eliottcassidy2000/math/blob/9908996095f7c2344b90e2ee7984b458b3bde94b/research/littlewood-gilbreath-two-moment-alias-on-actual-primes.md).
