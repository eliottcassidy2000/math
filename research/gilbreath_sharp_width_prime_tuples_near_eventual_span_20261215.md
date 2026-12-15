# Actual prime tuples approach the two sharp-width span slopes

The [exact admissible scale law](https://github.com/eliottcassidy2000/math/blob/52f5588b54dda9aa81c4d32a224a393ca96c7d61/research/gilbreath-mod-five-sharp-width-eventual-all-scale-span-law.md) uses a positive translation m and scale s to generate thirteen half-gaps. The [sharp onset certificate](https://github.com/eliottcassidy2000/math/blob/dc03ba178e9d47ec3536d30e4a8c8116e87a067c/research/gilbreath-torsion-tent-sharp-scale-law-onset.md) puts the last exception at s=16016. These results minimize over wheel-admissible patterns, not over prime tuples. There is an unconditional transfer of its two leading slopes to **fourteen primes, not necessarily consecutive**, on arbitrarily large scales in every scale residue. Freezing the exact additive correction destroys the hypothesis that makes the transfer work.

## Uniform transfer in scale boxes

Put M=15015, and fix any residue r modulo M. Let w=155 when 3 divides r, and w=87 otherwise. For its minimum-sum shape z, let B_i be the sum of its first i coordinates, i=0,...,13. Here are the two rows:
```text
87 : 0 0 0 1 4 10 12 19 21 27 30 31 31 31
155: 0 0 0 1 4  4  8 17 21 21 24 25 25 25
```
Set P_i=a+2im+2B_i s. Then the P_i are increasing for positive m,s and their span is 26m+2B_13 s. Their ordered differences are exactly those used in the sharp-width construction.

There is a fixed c>0 such that, for every sufficiently large real X, one can simultaneously have
```
X <= s <= 2X,   s = r (mod M),   X <= a <= 2X,
0 < m <= X/(log log X)^c,         P_0,...,P_13 all prime.
```
In fact there are at least a positive residue-dependent constant times X^3/((log X)^14 (log log X)^c) such triples. In each residue class the limiting lower span slope is therefore 62 or 50 even with all fourteen labels prime (without consecutiveness): the wheel law supplies the lower bound and the displayed prime tuples approach it with sublinear excess.

**Proof.** Let m_r be the minimum positive legal wheel residue from the scale law. Set W=2M. Fix s to either lift of r modulo W and m=m_r modulo W; take a in one class a_r modulo W making all fourteen P_i units at the primes dividing W. Such a_r exists from the local wheel tests and the fact that the offsets are even. Substitute the three affine progressions into the P_i. Their linear parts are W(1,2i,2B_i) in parameter order (a,m,s), so no two are proportional. At primes dividing W the forms are all fixed units. At any p not dividing W, the chart is invertible, and (a,m,s)=(1,0,0) mod p is a simultaneous unit witness. In particular the singular series is positive: outside finitely many primes the zero hyperplanes have measure 1/p and pairwise intersections 1/p^2, so the normalized local factors are 1+O(1/p^2).

Apply [Tao–Teräväinen, Theorem 1.6](https://arxiv.org/html/2107.02158#Thmtheorem1.6) to the convex box in lattice coordinates, with a,s in [X,2X] and 0<m<=X/(log log X)^c. Its volume is X^3/(W^3 (log log X)^c); every P_i is positive and of order X. The theorem's additive error is O(X^3/(log log X)^eta) for a fixed eta>0, uniform in the box. Take c<eta, uniformly over the two templates and all residue charts. The weighted main term dominates. For each i the parameters with P_i a proper prime power number O(X^(5/2) log X), by fixing m,s and counting powers up to O(X). Their contribution even after multiplying fourteen logarithmic weights is negligible. Removing those and dividing by O((log X)^14) proves the count. The use of a shrinking box is what yields the quantitative excess bound rather than just a fixed relative tolerance.

## Why the exact additive wheel correction is different

On this residue class the exact law has bounded m=m_r. With m fixed the linear part drops to (1,2B_i) on (a,s), and equal consecutive B_i collapse to parallel forms. The sharp maximum subset satisfying the no-parallel-forms condition is **10** for word 87 and **8** for word 155, by the two lists above. Every such choice of one index per distinct B_i is itself attained by infinitely many prime tuples on the fixed-m chart: use the same local witnesses (for p not dividing W, a chart value of m is fixed, but p>=17 and fourteen forbidden a residues cannot cover p) and the two-dimensional linear-forms theorem.

The full demands include the initial fixed-step triple a,a+2m,a+4m. Uniformly bounded additive excess for the full pattern along infinitely many scales with a tending to infinity would force some fixed m to recur infinitely often, hence infinitely many prime triples of a fixed common difference. It is not a conclusion of the finite-complexity theorem. This is the same structural split as [prime points in winner chambers](gauss_gilbreath_prime_chambers_gtz_20261214.md) versus their [marked wheel colors](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-rootless-wheel-colors.md), but here the dimension loss comes from optimizing the span. The number of unspecified interior positions grows with s. The argument does not remove those primes and gives no occurrence assertion in the consecutive-prime Gilbreath array.

### The scale separation required for consecutiveness

In fact none of the tuples in the stated comparable-height box can be consecutive once X is large. The [Baker–Harman–Pintz short-interval theorem](https://doi.org/10.1112/plms/83.3.532) gives next-prime gaps O(a^(21/40)) at a large prime a. Iterating a fixed thirteen times keeps the endpoints a+O(a^(21/40)); thus a consecutive block of these shapes must satisfy 2B_13 s+26m=O(a^(21/40)). In particular a is at least a constant times s^(40/21). This rules out the entire shape at comparable height, not just one poor choice of m. A consecutive-prime transfer has to work in a power-thin scale range and also exclude the interior primes. The volume argument above only pays for a doubly-logarithmically thin range.

### Marked entrances transfer all six slopes

The same proof applies after fixing the entrance to any unit u mod 30 and s to any residue r mod M. Use the eventual winning word and any compatible positive m residue from the [six-slope marked entrance table](https://github.com/eliottcassidy2000/math/blob/e3c20963db1bfbf44bbadbb5e0e790404cd1e98d/research/gilbreath-mod-five-marked-entrance-six-slopes.md). The class a_r now has prescribed reductions at 2, 3, 5 from u; choose its remaining reductions at 7, 11, 13 from missing offset classes. No other part of the proof used the freedom to choose the entrance. Thus all six leading slopes 50, 58, 62, 76, 106, 234 occur as limiting lower slopes of actual fourteen-prime tuples in their specified phases, with the same form of sublinear excess and the same obstruction to consecutiveness at comparable height. In particular the marked 234 versus unmarked 62 difference is not an artifact of studying only numerical wheel occupancy.
