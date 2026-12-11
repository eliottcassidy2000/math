# A six-shift obstruction for the triadic Pollock shell

I use the normalized 3-adic local factor F of the centered five-cube shell from the [Petersen calculation](https://github.com/eliottcassidy2000/math/blob/cb7662a6edb09a8a4a2a15daab4645060dd906d0/05-knowledge/results/clebsch_mod3_petersen_and_exact_pollock_norm_correlations_20261211.md). Specifically F is zero at odd valuations, equals c_b on units with residue b, and satisfies F(9x)=3F(x), where c_1=20/9 and c_2=30/9. Values at zero do not affect Haar integrals. Let C(H) be the Haar integral of ∏ F(x+h), over x in Z_3, for a finite set H of distinct 3-adic shifts. Its factors are positive where supported, and the integral is finite: sufficiently small disjoint neighborhoods of the individual singular points leave at most one unbounded factor, which is integrable.

## Exact all-order recursion

For a=0,1,2 form the cluster H_a of shifts with a+h=0 mod 3, and let W_a be the product of c_(a+h mod 3) over the other shifts. The contribution from x=a mod 3 is:

* W_a/3 if H_a is empty.
* Zero if H_a has more than one residue modulo 9.
* Otherwise choose b in 0,…,8 with b+h=0 mod 9 for every h in H_a. The contribution is (W_a/9)·3^|H_a|·C({(h+b)/9 : h in H_a}).

Indeed, the exceptional cluster must now have even positive valuation, hence every one of its arguments must be zero modulo 9. There is then only one live second digit. Substitute x=b+9y and use scaling. The recursion ends at singleton clusters since any two distinct shifts have finite difference valuation. The empty and singleton values are respectively 1 and μ=(c_1+c_2)/2=25/9, the latter by separating units and the ball 9Z_3. This builds a finite weighted trie reading two ternary digits per split. Keeping just the pairwise difference valuations does not in general retain the needed unit residues.

## First loss of joint support is exactly six

If |H|≤5, some residue class modulo 3 has at most one shift. Its complementary x-class contributes strictly positively by the empty or singleton rule. For six shifts, the correlation vanishes **if and only if** each residue modulo 3 has exactly two shifts, and within each pair the shifts are distinct modulo 9. Necessity: if a class is empty or singleton there is a positive term, so all have two; if a pair shares its residue modulo 9, its descended two-point integral is positive by the same at-most-five result. Sufficiency: all three first digits then fail the second-digit condition. Example: H={0,1,2,3,4,5}. This is an actual local obstruction: there is no x at which all six norm targets have even valuation, so not all six can be represented in the centered shell. It is not a claim about unrestricted Pollock sums.

All pairs of six shifted reads can therefore correlate positively, and all five-element subcollections have a common support, while the full product is identically zero off its finitely many exceptional points. Among six-subsets of Z/9 there are exactly 3³=27 vanishing patterns (choose two from each of three classes).

## Two distinct higher-order effects

* H={0,1,3} and H'={0,2,3} have the same labeled pairwise difference valuations after mapping 1 to 2. Their full pairwise Gram data, meaning the three pair correlations and identical first moments, agree. The triple integrals do not: C(H)=(c_1²c_2+c_2²μ)/3=34500/2187, whereas C(H')=(c_2²c_1+c_1²μ)/3=28000/2187. The missing coordinate is the orientation of the singleton residue relative to the doublet, because c_1≠c_2.
* For a nonempty H of size m, dilation of all shifts by 9^r has the exact rule C(9^r H)=A_m Σ_{j=0}^{r−1} 3^{(m−2)j} + 3^{(m−2)r} C(H), where A_m=(c_1^m+c_2^m)/3. At each common level the unit lanes contribute A_m, the odd-valuation lane contributes zero, and Haar scaling on the surviving ball is 1/9. The pair grows linearly in r, but each fixed correlation of order m>2 grows geometrically in r. This is the higher-order counterpart to the two-point logarithmic singularity. Neither the six-shift obstruction nor the atypical moments can be recovered by keeping only the common-depth scalar.

The weighted trie is a precise version of a ternary inheritance rule: at a chosen first digit all but one branch have already paid their weight, and the active branch keeps just enough marked residue data to decide the next step. This also locates the distinction between a single local support obstruction and finding integral representatives simultaneously.

Replay: `03-artifacts/scripts/hadamard_pollock_triadic_correlation_trie_replay_20261211.js`. Finite truncations use the integer multiplier 9F and set unresolved deepest points to zero. Direct enumeration agrees with the recursion on forty depth checks and every subset of at most six residues modulo nine (465 checks).
