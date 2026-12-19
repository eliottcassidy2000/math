# Every dyadic Collatz cylinder realizes every sufficiently late first hit

This strengthens the [two certified phases](https://github.com/eliottcassidy2000/math/blob/f254d38ddf016b9800205faf659290da71942a12/research/hadamard-collatz-reversible-quotient-certified-phase-density.md) from parity of the hitting time to its entire eventual spectrum.

Use shortcut Collatz T and let τ(x)=min{j≥0:T^j(x)=1} when this number exists. Fix a residue r mod 2^k, choose 1≤r≤2^k, and put b=T^k(r). Let s be the number of odd steps among the first k. Then T^k(r+2^k t)=b+3^s t for t≥0. For **every** integer H with

    H−k ≥ max(2k+4, 2·3^s+2),

there exists x≡r mod 2^k with exact first hit τ(x)=H. In particular the missing first-hit times in any fixed cylinder form a finite set, without assuming Collatz.

## One odd step, with two independently placed blocks of halvings

Put L=H−k. Choose an even m with

    4 ≤ m ≤ 2·3^s+2,
    2^(−m) ≡ 1−3b·2^(−L) (mod 3^(s+1)).

The right side belongs to the group of units congruent to 1 mod 3. The powers of 4 generate this group: 4 has order 3^s by v₃(4^(3^j)−1)=j+1. The 3^s consecutive even exponents from 4 to 2·3^s+2 give the required unique representative. This also works for s=0, when m=4.

Set

    a=(2^m−1)/3,  e=L−m,  y=2^e a.

Here a is an odd integer ≥5; T(a)=2^(m−1), so τ(a)=m and τ(y)=e+m=L. The chosen congruence gives y≡b mod 3^s. Also y≥(5/16)2^L>b, since b≤4^k by T(z)≤2z for positive z. Thus x=r+2^k(y−b)/3^s is a positive integer in the specified cylinder, with T^k(x)=y>2. It could not have visited 1 before time k (it would still be on the 1↔2 cycle). Hence τ(x)=k+L exactly.

An exact constructive repair sits behind the formula: merely inserting initial halvings gives a sparse progression of hitting times. Moving one odd step between two halving blocks fills every missing congruence, while leaving the entire old parity prefix unchanged. The family does not show that any preassigned start has finite hitting time; it explicitly selects a different seed for each target time. No claim about other automorphism-tower loops follows.
