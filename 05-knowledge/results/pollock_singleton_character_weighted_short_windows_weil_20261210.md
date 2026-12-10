# Pollock singleton shift marks: character-weighted error in short windows

**Status:** PROVED for local residues. This does not give integer representations, even on intervals covered by the statement.

Use the [joint S₃ shift independence theorem](pollock_singleton_shift_independence_20261210.md) for T(x)=(x³−x)/6. For p>3, k<p distinct shifts, and a prescribed pattern with a hits and b=k−a misses, the number of matching t in a cyclic interval I⊆F_p of length H is
```
H (2/3)^a (1/3)^b +
    O((k+1) (5/3)^a (4/3)^b √p log(2p)).
```
For the full field omit the logarithm. More generally the logarithm can be replaced by (1/p) times the sum of absolute Fourier coefficients of the window indicator, which is 1 for the full field. All constants are absolute, uniform also when the shift branch sets touch.

In the full field every pattern occurs for k≤(1/2−ε)log p/log 4 for fixed ε>0 and sufficiently large p; the all-hit pattern alone allows log(5/2) in place of log 4. For H≥p^(1/2+δ), every pattern occurs when k≤(δ−ε)log p/log 4, with the same all-hit improvement (0<ε<δ). These are sufficient ranges, not optimality statements.

## Pay for only the three character ranks

On the unramified line U, Frobenius on each cubic acts as identity, a transposition, or a 3-cycle. Write 1, s, v for the trivial, sign, and standard characters of S₃, of ranks 1,1,2. Then
```
hit  = (2 − s + v)/3,
miss = (1 + s − v)/3.
```
Evaluate on the three conjugacy classes (v takes values 2,0,−1). In the product expansion the trivial term is α=(2/3)^a(1/3)^b. The sum of absolute coefficients times the ranks of all product terms is (5/3)^a(4/3)^b, not the order 6^k of the splitting group. The full product geometric group proved in the linked note means every nontrivial product term has no geometric invariants. All its local monodromy is tame, since the group order is prime to p.

Let e_p(ut) be the additive twist. The Grothendieck–Ogg–Shafarevich formula and the [compact-support Deligne bound](https://web.math.princeton.edu/~nmk/mellin246.pdf#page=32) give O((k+1)rank·√p) for the complete sum of each nontrivial term. There are at most 2k finite punctures, and adding e_p(ut) for u≠0 adds Swan conductor equal to the rank at infinity. Such a twist cannot create an invariant, because a nontrivial wild inertia scalar multiplies the previously tame representation. This also bounds the twisted trivial term; the untwisted trivial term gives α|U|. Thus the Fourier coefficients of the pattern error on the complete field all obey the stated square-root bound with the weighted rank sum. The at most 2k excluded finite branch values can be restored with error O(k) in each coefficient (or after completion by the same interval error budget).

Finally Fourier inversion restricts to the interval. The geometric-series expression for its Fourier transform gives normalized L¹ norm O(log(2p)), uniformly in H and the starting point. Relative to the main term the rank factor is (5/2)^a4^b. These statements concern t in a local congruence chart, not the [short integer Pollock interval](https://github.com/eliottcassidy2000/math/commit/8efe1daf9eb73a8fbcb532af851c075f3042cf06), where an actual five-term representation needs more than the singleton residue.
