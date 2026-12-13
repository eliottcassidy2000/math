# Two marked prime cliffs around one fixed Gilbreath cone

Work on the **actual consecutive-prime** half-gap array. Let D take successive absolute differences and let Δ take successive signed forward differences. A block of consecutive primes has an interior half-gap vector x; L and R are the actual half-gaps to the immediate predecessor and successor primes. No distribution assumption is made about L−R.

The [common integral lift for even and odd Gilbreath tests](https://github.com/eliottcassidy2000/math/commit/c31c4aa2e58307cb380fe7303f2050fa73a5195a) glues signs and residues in one integer trajectory, but not on actual primes. This note proves an actual-prime construction with a fixed inner chart and arbitrarily large **simultaneous** outer gaps. The arithmetic input is the Maynard–Tao admissible linear-forms theorem as stated in [Banks–Freiberg–Turnage-Butterbaugh, *Consecutive primes in tuples*, Theorem and proof of Theorem 1](https://www.impan.pl/shop/en/publication/transaction/download/product/83188#page=1). We adapt their CRT killing of intervening noncandidate slots, extending it on both sides and freezing one inner shape as clearance grows. This is unconditional, and it is not a proof of the left-edge Gilbreath conjecture.

## Theorem: common finite chart, arbitrarily high two-sided entrances

Fix a depth h≥1, a modulus m≥1 for half-gaps, and a prime residue class a mod 2m with gcd(a,2m)=1. There exists a **single fixed** vector x=(x₁,…,x_d) of positive multiples of m, d≥h, realized by consecutive primes all congruent to a mod 2m, such that:

1. For every K there are arbitrarily late occurrences of exactly this inner shape for which both bordering half-gaps L,R are >K.
2. Every row inside x is positive and satisfies D^j x=Δ^j x. Put B=max x. If L,R>dB, then for 0≤j≤d the two extreme heights in the actual cone on (L,x,R) are
```
L_j = L−s_j,        s_j = Σ_(0≤i<j) (Δ^i x)_1;
R_j = R−t_j,        t_j = Σ_(0≤i<j) (Δ^i x)_(d−i).
```
For j<d the middle is the fixed row Δ^j x; for j=d only the two extremes remain. The last apex is `|L−R−κ|` with the **same signed integer** κ=s_d−t_d∈mZ at all occurrences. Both exterior lifts preserve their initial residues modulo m at every intermediate depth; the full losses s_j,t_j are shared as integers across all reductions at prime powers dividing m. Each loss is between 0 and jB.

Thus every fixed row of the actual prime-gap triangle has arbitrarily high bulk entries, even next to a fixed bounded interior cone with prescribed congruence. No argument for Gilbreath can first make an entire sufficiently deep fixed row binary or cap its whole bulk uniformly. What remains is control at the fixed **leftmost** site starting at 3, not the possible shapes arbitrarily far to its right.

## One prime origin for the interior and both clearances

Choose k large enough that the linear-forms theorem returns at least h+1 primes among k admissible forms. Fix Q divisible by 2m and every prime up to k, and an integer R₀>2^(k+1). Take candidate offsets b_j=Q R₀^j for 1≤j≤k, independent of the desired clearance N. For each integer offset v in [b₁−N,b_k+N] other than these k offsets, choose a separate prime q_v>2m+b_k+2N. These primes are distinct and avoid every nonzero difference b_j−v. Prescribe the **single origin** z≡a (mod 2m), z≡−v (mod q_v) for every forbidden v, and write z=z₀+An with A the CRT modulus. For large n, z+v exceeds its assigned divisor q_v and is composite at every forbidden position.

The k forms An+z₀+b_j are admissible. At primes dividing A the origin choices keep each form nonzero: a is a unit at primes dividing 2m and q_v does not divide b_j−v. At primes not dividing A, if q≤k all offsets coincide mod q so at most one residue of n is forbidden, while for q>k at most k residues can be forbidden. All slopes are the same positive A and pairwise determinants are nonzero because the b_j are distinct. Thus Maynard–Tao supplies infinitely many n with at least h+1 prime hits. The other positions in the entire cleared interval cannot be prime, so the hits in the candidate set constitute consecutive primes. Their immediate exterior gaps are at least N before halving, independently of which candidates succeed.

For a given N pass to an infinite set with one exact candidate subset S_N of prime hits; this is possible as the list of subsets is finite. As N runs through unbounded integers, one fixed S occurs for an unbounded set of N. This freezes all the inner normalized differences, while the clearances on both sides can be chosen larger than any target. It does not give a bound on how early the first occurrence is, or comparability of the two gaps. Those are genuinely different global problems.

## The signed simplex inside the prime block

If b_s,b_t,b_u are consecutive selected offsets in increasing order, then
`(b_u−b_t)/(b_t−b_s)>R₀−1`.
Indeed b_u≥R₀ b_t and b_t−b_s<b_t. Consequently each inner half-gap exceeds 2^k times its predecessor. In any binomial stencil Δ^j x_r, with j≤d−1<k, the coefficient of the last entry is +1. The sum of the absolute values of all the earlier terms is at most (2^j−1) x_(r+j−1), smaller than that last entry. Hence every signed stencil is positive and unsigned iteration agrees with it everywhere inside the cone. As the top inner vector lies in [0,B], every unsigned inner row lies there too, so the signed rows here satisfy the same cap.

At the left boundary the next operation subtracts the neighboring inner height from the previous outer height: through step j the outer stays at least L−jB. The inequality L>dB keeps that comparison positive before the last step; the same holds on the right. Induction gives the exact s_j,t_j formula. After both boundaries reach the final two-cell row, there is no reason to choose one sign for the last join, so its remaining apex is the absolute value of their signed difference. This is the overlap datum: replacing L,R by their congruences cannot recover L−R even though it gets every mod-m chart right.

## What this says about the absolute-shtuka route

A marked integral comparison must retain both a residue and an archimedean height (here L−R in the common origin chart). The CRT is only the existence step; Maynard–Tao changes it to a statement about physical primes, and then the exact signed gluing still leaves the height difference uncontrolled. This matches the distinction in the integral-shtuka experiments but supplies no absolute shtuka. The theorem gives a falsifiable next requirement for a left-edge proof: it must use where a cone lies relative to the prime-3 anchor or a mechanism excluding arbitrary transported bulk heights from reaching that anchor; checking all fixed-depth bulk cones against a universal cap cannot suffice.


## Consequence for replacing the terminal gap by its residue

A concurrent seminar observation finds terminal parity replacement safe on the first 3,500 **anchored** prime prefixes, using midpoint merges along the unchanged neighboring diagonal. It cannot hold identically on translated consecutive-prime blocks, even if parity is replaced by an arbitrarily large fixed residue modulus. Take the proved block ending with (x,R), dropping the left exterior gap. Replace R by the least nonnegative representative r≡R mod m. The entire replacement cone is at most max(B,m−1) by the max principle. The true prime block has right edge R−t_j at every depth j≤d and hence all its right marks are larger than that cap when R>dB+max(B,m−1). In particular at depth d the two apices differ. Both calculations start from the same parity data if m is even, and from the same mod-m top heights for any m; the discrepancy is purely a lift of the last height. This is not a counterexample to the finite anchored census: the intervening driver for a prefix from prime 3 is not the bounded interior driver of this bulk block.

## Three archive transfers

- [998001 complement lift and digit-cube basin law](https://github.com/eliottcassidy2000/math/commit/06decbb056fc2cff265ba0a9caa1ac9efd5671c1): an extra residue level keeps its carry rather than declaring lower-level agreement to be equality. Here the two exterior lifts retain their integer losses, not just their common reduction.
- [Cyclic shore cut-tree anchors for Erdős #600](https://github.com/eliottcassidy2000/math/commit/e4593eddb2835fd210dd93199a33da08b96c3940): a marked anchor distinguishes locally feasible residue cuts from the global chart. Here the actual prime-3 anchor distinguishes the problem from bulk witnesses.
- [Common Smith excess and global height](https://github.com/eliottcassidy2000/math/commit/da756ad8d6d931a5bdbdf2b8afd3ea95947ddcd1): realizing common local residues and controlling the size in that frame are separate steps. The fixed κ is a literal signed seam loss in an actual prime chart; it is not a bound on L−R.
