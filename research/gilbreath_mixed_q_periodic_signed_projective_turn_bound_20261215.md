# Signed projective turns improve the mixed-periodic prime packet bound

For an odd prime q, suppose a packet of consecutive primes greater than q has nonzero constant residue for the first-fold absolute **half-gap** differences. Suppose also that the strict signs are a prefix of a mixed q-periodic word. Then its length (input primes) is at most
```
q² − q^(3/2)/sqrt(3) + O(q).
```
The implied constant is absolute. This improves the earlier coefficient 1/4 in the [phase-turn bound](https://github.com/eliottcassidy2000/math/blob/6ed2c81f7364de9b8feb41f52bd8106b99be0246/research/gilbreath-mixed-periodic-sign-phase-turn-bound.md) under the same periodicity hypothesis. It is not a bound for unrestricted Gilbreath runs.

## Zero times and sign reversal

Use the earlier normalization r_(j+kq)=D_j+A_j k, A_j=B_q+Cj, C the nonzero sign sum modulo q. There is one exceptional phase A_j=0. At every other phase let K_j∈{0,…,q−1} be its unique zero block. Let t be the number of nonzero input residues before the first zero in the extended recurrence, and n=q−1−floor(t/q). Each K_j lies in a common interval of width n, and t≤q²−qn−1. We can assume 2n<q; otherwise the desired asymptotic bound is weaker than this immediate estimate.

For triples skipping the exceptional phase, put a=K_(j+1)−K_j and b=K_(j+2)−K_(j+1). Their feasible lattice pairs lie in
```
H_n = {(a,b): |a|≤n, |b|≤n, |a+b|≤n},
J(n)=|H_n|=3n(n+1)+1.
```
Write z=A_j/C, which is injective as a function of j and is nonzero on a legal triple. The second-difference equation is
```
z(b−a)+2b = −σ_j/C .
```
At a turn a≠b the denominator is invertible. Replacing (a,b,σ_j) by (−a,−b,−σ_j) gives the **same** phase z, not another possibility. We can therefore count every turn as if σ_j=+1, taking at most
```
T₀(n) = J(n) − (2 floor(n/2)+1)
```
phase labels. The subtracted term is the diagonal in the hexagon. This is a count of possible phase labels, not an assumption that actual turns match any chosen sign sequence.

## Straight runs and a second compression

Let s be the least positive absolute representative of either sign of (2C)^−1 modulo q. If s>n there are no straight triples: a=b would demand a=b=±s. Otherwise:

1. **Primitive directions.** The two possible right sides in the equation are ±2s. At a turn write z=−2(b−δ)/(b−a), δ=±s. The translated pair (a−δ,b−δ) lies in H_(n+2s). Divide both coordinates by their integer gcd and identify opposite directions. This preserves z: the gcd divides the nonzero integer b−a of absolute value <q. In particular primitive pairs cannot both have even coordinates, yielding the finite upper bound
```
T₁(n,s) = [J(n+2s) − J(floor((n+2s)/2))]/2
```
on turns. This crude parity sieve suffices for the uniform estimate.

2. **Entry labels pay for the length of a straight run.** Consider a maximal run of straight triples of slope b=εs, ε∈{−1,1}. If it does not start at the left endpoint of one of the at most two nonexceptional segments, its predecessor triple is a turn with outgoing b. The right side of that entry equation cannot equal 2b, as that would force z=0. It must equal −2b, whence
```
         z = −4s/(s−a'),   a'=ε a .
```
Thus a' fixes the same phase regardless of slope sign; it can enter **at most one** run, not one run in each direction. If the run contains r straight triples, the r+1 consecutive steps of size s fit inside the zero-time interval. A preceding step a'≥0 consumes a' of the same width. Hence r≤(n−max(a',0))/s. The two possible endpoint runs together contribute at most 2n/s. Summing the entry cap over a'=−n,…,n gives an upper bound (3n²+5n)/(2s) on all straight triples.

At least q−5 phase triples are legal. We obtain the explicit inequalities (for 2n<q):
```
q−5 ≤ T₀(n),                                      if s>n;
q−5 ≤ min(T₀(n),T₁(n,s)) + (3n²+5n)/(2s),          if 1≤s≤n.
```

For 1≤s≤n/16, T₁(n,s)≤(9/8)(9/8)²n²+O(n), while the straight bound is at most (3/2)n²+O(n). The combined coefficient 729/512+3/2 is strictly below 3. For s>n/16, use T₀ and the straight contribution O(n); if s>n it is zero. Uniformly q−5≤3n²+O(n), hence n≥sqrt(q/3)−O(1). Substitution in the bound for t proves the result. With a fixed slope s admitting straight runs, the elementary parity sieve further gives q−5≤(9/8+3/(2s))n²+O_s(n), a stronger leading coefficient in that subfamily.

This uses the [marked lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) distinction: the zero-time window bounds the actual integer increments first; only then can one quotient their directions without losing the bound. Congruence of unsigned cells alone would not give the entry-length constraint. The genuine-prime implication uses only nonvanishing of the normalized prime residues, not any assumption of independent signs.

The concurrent [square-sieve proof](https://github.com/eliottcassidy2000/math/blob/b45e19d4d3587cbaeac501eff0cac04d48dcbd5e/research/gilbreath-periodic-phase-projective-turn-bound.md) gets the same uniform leading term and O(q) error by using two small divisors in a bounding square. The [primitive hexagon estimate](https://github.com/eliottcassidy2000/math/blob/7b2682a1b06afb52f0fa875472277e6e58ea10b9/research/ramanujan_gilbreath_periodic_fixed_drift_primitive_hexagon.md) sharpens the fixed-drift coefficient further. I replayed the explicit inequalities on all 34,942,920 mixed template/seed pairs at q=3,5,7,11,13,17; the exact input maxima were 7,18,35,82,112,187. See also the [sparse-defect Kloosterman bound](https://github.com/eliottcassidy2000/math/blob/4c889a1de899747e2604ef4f47b2bc7234a10dcd/research/gilbreath_one_defect_periodic_kloosterman_and_exact_zero_gaps_20261215.md), which uses long constant stretches instead and obtains a subquadratic packet bound.
