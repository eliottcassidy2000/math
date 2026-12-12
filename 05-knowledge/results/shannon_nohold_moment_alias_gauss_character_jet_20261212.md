# Character-by-character ramification of exact no-hold moment aliases

This generalizes the special conductor-17 constraint in [Heraclitus's visible-mass theorem](https://github.com/eliottcassidy2000/math/commit/834f22d8c226676f4f3a8b2fb3c2a8cb97aae03c). It is an exact local test on the *folded cyclotomic jet*, not sufficiency for realizing a physical moment alias.

Fix an odd prime p. Let H=<−1,2> in F_p^×, h=|H| and d=(p−1)/h. In an exact no-hold alias supported on reduced conductor p, write v_C for the common normalized signed phase-weight difference on the H-coset C. The sum of the v_C is zero, by equal fixed mass and equal coset sizes. A common p-power factor in all physical sizes can be divided out; hence write physical sizes as p u for odd u prime to p, and index v_C by those multiplier residues. The common inversion and unit factor from the growing filter merely permute the character labels.

Let omega be the Teichmüller character to Z_p^×. Define for j=1,...,d−1
```
gamma_j = (1/d) sum_C v_C omega(c)^(j h),   c in C.
```
If moments through degree R agree, then for every j
```
v_p(gamma_j) >= max(0, ceil((R−j h)/(p−1))).
```
Moreover these conditions are *equivalent* to the character-folded cyclotomic element belonging to (zeta_p−1)^R. In particular the exact Z_p index of the allowed folded-jet lattice inside the sum-zero orbit lattice is p^sum_j max(0,ceil((R−j h)/(p−1))).

**Proof.** Write k_u for the signed multiplicity difference and D(X)=sum_u u k_u X^u. Equal moments 1 through R force (X−1)^R to divide D (check the falling factorial derivatives at 1). Thus T=D(zeta_p)+D(zeta_p^−1) lies in (zeta_p−1)^R. Its coefficient at any nonzero residue a is precisely v_(aH). Fourier inversion on the quotient F_p^×/H gives
```
T = sum_(1<=j<d) gamma_j tau_j,
tau_j = sum_(a=1)^(p−1) omega(a)^(−j h) zeta_p^a.
```
The constant character is absent. In the discrete valuation normalized by v_pi(zeta_p−1)=1, each tau_j has valuation exactly j h. Indeed expand zeta_p^a=(1+pi)^a. For n<j h the coefficient of pi^n is divisible by p: modulo p it is the sum of a^(−j h) times a polynomial in a of degree n. At n=j h it is a unit, since the contribution from the leading term of binom(a,j h) equals −1/(j h)! modulo p and every lower term sums to zero. Earlier p-divisible terms have valuation at least p−1>j h. Thus the terms gamma_j tau_j have distinct valuation residues mod p−1; the minimal one cannot cancel. The bound and its converse for T follow. The Fourier transform is integral and invertible because d is a p-adic unit, so counting its coordinate constraints gives the index.

**Examples and physical consequence.** At 17 the values are h=8, d=2, so the sole nonconstant component gives the known exponent ceil((R−8)/16) once positive. At 31, where doubling has order five, h=10,d=3. The two nonconstant components first incur a forced 31 at R=11 and R=21, respectively; their requirements are not interchangeable. In general all the v_C are divisible by p^E for E=max(0,ceil((R−(d−1)h)/(p−1))). If the alias is nonzero, a positive coset uses at least (h/2)p^(E+1) visible sites on its side: it has h/2 signed classes, each carrying at least p·p^E positive weight. This lower bound keeps discrete phase information that the numerical norm bound discards.
