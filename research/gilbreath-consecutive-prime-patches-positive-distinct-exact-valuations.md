# Actual consecutive primes give nonzero, collision-free Gilbreath patches with exact valuation staircases

The [bounded congruent-prime patch obstruction](https://github.com/eliottcassidy2000/math/blob/63142ef74c75260e34b7692abaa0f969096572c2/research/collatz-fermat-factor-641-receipt-clock-and-prime-run-obstruction.md) permits zeros or repeated heights. These are not necessary. A lacunary admissible tuple forces a much stronger patch on an actual consecutive block. The large place controls the ordinary sign; the small place controls the p-adic height.

**Theorem.** Fix a block length m≥2, a positive modulus Q, and a finite set P of primes (optionally including primes not dividing Q). Infinitely many occurrences of one fixed bounded-span gap vector of m consecutive primes have the following properties. In the triangle of iterated absolute differences below that block:

1. Every cell is a **positive** multiple of Q. All m(m−1)/2 cells below the prime row are pairwise distinct.
2. For every p in P, the valuation of every cell depends only on its top interval's left endpoint. It increases strictly as that endpoint moves right. In particular it increases strictly across each row.
3. For each p in P and any prescribed b≥1, the normalized unit (after dividing by that cell's exact p-power) is fixed up to the parity of the depth, modulo p^b. This is simultaneous for the specified primes.

This is a local entry of the actual prime difference triangle at a late column. It asserts neither that the patch reaches the leading prime-2 wall nor any joint growth rate for m and the starting prime.

## Construction

Take K large enough for m in [Banks–Freiberg–Turnage-Butterbaugh, Theorem 1](https://arxiv.org/abs/1311.7003). Let C be a multiple of Q and of the product of the primes at most K. Take an integer B>2^(m+1)+1 divisible by p^b for all p in P. Use the K shifts
```
h_i=1+C B^i,        0≤i<K.
```
This tuple is admissible. At any prime ≤K the shifts occupy only the class 1; at a prime >K there are too few shifts to occupy every residue. Each shift is also coprime to Q. Apply the theorem with common linear coefficient Q: a fixed m-element subset of the shifts produces m consecutive primes along infinitely many translations Qn. Write the selected indices as i_0<...<i_(m−1). The span is at most C(B^(K−1)−1), independent of n.

On the interval j,...,j+d, the signed d-th difference for d≥1 is
```
L(j,d)=C Σ_(t=0)^d (−1)^(d−t) binom(d,t) B^i_(j+t).
```
Its largest place has coefficient +1 and dominates all earlier places: those earlier places total at most (2^d−1) B^(i_(j+d)−1) in absolute value. Hence every signed difference is positive, so induction shows it equals the corresponding iterated **absolute** difference.

For distinct intervals, the coefficient vectors are distinct. If right endpoints differ then the last nonzero place differs; if right endpoints coincide and depths differ, the next coefficient is −d and distinguishes them. In the difference between two coefficient vectors every coefficient has magnitude at most 2^m. The top unmatched place still dominates all lower places by the geometric-series bound because B−1>2^m. Thus there is no collision between any two cells, including cells in different rows.

For p in P the first place, with coefficient (−1)^d, is the unique term of least valuation: after removing C B^i_j all later terms are zero modulo p^b. Consequently
```
v_p(L(j,d)) = v_p(C)+i_j v_p(B),
L(j,d)/p^v_p(L(j,d)) ≡ (−1)^d · (C/p^v_p(C)) · (B/p^v_p(B))^i_j (mod p^b).
```
The valuation never uses the archimedean largest place. The two ends of the same interval therefore give independent exact information about its height and its divisibility. Since the tuple subset is fixed, both descriptions recur on one fixed integer patch.

## Consequence and boundary

Uniform exclusions based on fixed internal gap size, positivity, absence of height collisions, or a fixed finite set of low-order residue colors cannot by themselves rule out arbitrarily long fixed divisibility runs at arbitrarily late prime positions. The construction even rules out an argument that all such obstructive patches owe their persistence to a zero/reset. A scale-sensitive estimate can still hold: the span bound grows with the required triangle and the list of primes. Nothing here proves a global Gilbreath bound or a Cramér-scale gap bound.
