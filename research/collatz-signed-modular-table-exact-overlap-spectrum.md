# The two signed Collatz table rails: exact common quotients

Use the unhalved signed map on integers: E(x)=x/2 at even x and O(x)=3x+1 at odd x. Label the unique outgoing arc at x with the multiplication table of size |4x+1|. This is a bijection from arcs to positive odd sizes. The vertex 0 has the mod-1 table and a loop; positive x gives the 1 mod 4 rail, while x=-n gives the 3 mod 4 rail with positive coordinates n and odd move 3n−1. The latter starts 1→2, 2→1, 3→8 and 4→2 at sizes 3,7,11,15. In this disjoint labeling the positive 1→4→2→1 cycle uses 5,17,9; the labels 3,15,7 for it would come from the separate convention 4n−1 and cannot also be used there if table sizes are distinct. Neither convention proves uniqueness of the positive cycle.

## Literal board versus ring gluing

Draw every table at the same (0,0) corner, with named operands and least nonnegative entries. For sizes m and n the common rectangle is a square of side min(m,n). Entries agree there exactly when ij mod lcm(m,n) is less than min(m,n): equality is equivalent to one common least residue. In particular for coprime m,n the agreeing cells are exactly ij<min(m,n), since ij<mn. This is a literal divisor-hyperbola staircase, not a quotient map preserving addition.

For gluing that preserves both operations and the residue 1, the maximal shared quotient is Z/gcd(m,n). Over a finite bank, coherent named values in all charts come from one CRT register modulo the lcm, precisely when they agree on each pair's gcd. The chart can therefore have a large shared square of literal cells even when its ring gluing is trivial.

## Exact overlap spectrum of a path

In positive coordinates take a sign s in {+1,−1}, so m_i=4n_i+s. In table coordinates E:m↦(m+s)/2 and O:m↦3m+2s. A legal word w has no OO. If o and e count O and E, define C_w by starting (e,C)=(0,0), updating C→C+2^e and incrementing e on E, and updating C→3C+2^(e+1) on O. Then
```
2^e m_end = 3^o m_start + s C_w
gcd(m_start,m_end) = gcd(m_start,C_w).
```
The second equality follows by reduction at m_start and the fact that m_start is odd. So consecutive charts have no nontrivial ring overlap. Two steps give C=3 (EE), 7 (EO), or 3 (OE). For example 26→13→40 on the + rail gives 105 and 161, with gcd 7. On the − rail 30→15→44 gives 119 and 175, again gcd 7.

Every legal w fixes one start class modulo 2^(e+delta), where delta is 1 if w ends O and 0 otherwise. Pair each nonfinal O with its mandatory following E. Each paired OE or unpaired E is a bijection from its parity class to the 2-adic integers, giving one input bit per such move; a final O supplies one additional parity bit. Therefore m_start, conditioned on w, is uniform modulo every odd Q along each rail. If H is the odd part of C_w, every d|H occurs as an exact endpoint gcd, with conditional natural density phi(H/d)/H. In particular the entire one-word quotient-size spectrum is identical on the two rails.

More generally mark arbitrary times j by demands m_j ≡ a_j mod q_j (q_j odd). On the start cylinder, this is exactly the bank of linear congruences 3^o_j m_start ≡ 2^e_j a_j − s C_j (mod q_j), using prefix data. Divide each congruence by gcd(3^o_j,q_j) if possible, invert the remaining coefficient, and use generalized CRT pairwise compatibility on the reduced moduli. Every passing bank is realized by arbitrarily large starts, not merely a formal local point. If a common divisor d is required at a set of times including 0, the maximal possible d is the odd part of the gcd of the corresponding noninitial C_j.

## Sharp maximum with the counts fixed

When o=0, C=2^e−1. When o>0, put a=e−o+1. The maximum is attained at E^a(OE)^(o−1)O and equals
```
3^o(4·2^a−1)−7·2^e.
```
Indeed replacing adjacent OE by EO increases the same-denominator numerator by 4, hence still increases C after any common suffix. Move every spare E (not needed to separate two O's) to the front by such swaps, from the rightmost applicable gap first, or transport a spare leftward through the O's one at a time. This stays legal by only removing an E from a gap with a spare or from the suffix. Substituting the displayed extremal word, with OE affine map (3m+3s)/2, gives the formula. Every word of length at least two has an E, its first E makes C odd, and all subsequent updates preserve oddness. Hence the displayed bound is also an attained maximum shared quotient for length at least two and fixed counts. Length-one overlap is always 1.

## A finite-modulus barrier to a descent proof

For any negative signed start x, fixed time horizon, and odd Q, take positive x' congruent to x modulo 2^(e+delta)Q for its horizon word. It follows exactly the same word and has the same **signed** table residues 4x_j+1 modulo Q throughout. Actual board sizes on the negative rail are their negatives in this comparison. Thus the negative cycle starting at −5 supplies positive modular pseudo-returns through arbitrarily many specified laps at any fixed precision. A repeated modular cycle, even with its full move word and any finite bank of residue labels, cannot replace signed integer closure. For actual closure the exact identity is (2^e−3^o)m_start=s C_w. In particular the sign of 2^e−3^o distinguishes the two rails at an authentic nonzero cycle. Proving descent still requires a bound on the actual size or the affine offset relative to the same integer start.

The atlas's [same-address budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md) suggests keeping the accumulated offset, and the [signed endpoint Smith calculation](https://github.com/eliottcassidy2000/math/blob/e376c0dabd94ec3a5ac0a090a2ae375c7e7a7439/research/weil-nemenyi-mac-lane-composite-period-dirichlet-smith.md) suggests separating a visible quotient from the ordered record it forgets. The classical parity-cylinder background is [Bernstein–Lagarias](https://websites.umich.edu/~lagarias/doc/bernstein.pdf).

Replay: all 46,365 nonempty legal words through length 20 (130 length/odd-count groups) for the extremal formula; 320,000 prefix checks from starts 1–10,000 on each sign, through depth 16, for the affine identity and gcd formula.
