# Inverting the sparse tournament heat mark with one translated coordinate

**Result.** In the square four-port ensemble, the limit law of a single *marked, translated* coordinate determines which frequencies survive a vanishing-density family of regular substitutions and which fixed substitutions still register on that surviving lattice. With no growing families it recovers every replacement size and its multiplicity from one critical time and one dyadic phase subsequence. With growing families the precise information loss is a reduced conductor/phase alias. This concerns the marked row ensemble, not raw single-orientation error correction and not graphon descent.

## Input and limit law

Continue [Fermat's one-size sparse blow-up](https://github.com/eliottcassidy2000/math/blob/0e1849b1c53629777310dc85e7edba44afd3d13b/05-knowledge/results/fermat_kernel_resonance_sparse_blowups_20261212.md). Start with any odd regular tournament and replace vertices by regular tournaments of odd sizes from a fixed finite set. Keep singletons at all other sites. For each nonsingleton size d, assume its block count is eventually fixed b_d or tends to infinity, and that the total replaced vertex count is o(n). Put D equal to the lcm of the sizes used. The primitive integral kernel weight is D/d at every site of a d-block (including d=1). Indeed each block has total weight D and the interior regular skew matrix kills its constant vector. The kernel is one-dimensional: mod 2 the full skew matrix equals J+I, of rank n−1. The displayed weights are primitive by the lcm definition.

For the square class, use the independent uniform six row types of the cited model: after discarding the constrained coordinate, one site gives (0,0) with probability 1/3 and each of ±e_1, ±e_2 with probability 1/6. For m=2^r normalize the output by multiplying by D^{-1} modulo m, so a d-site contributes d^{-1} times its random row. Thus the Fourier factor of a d-site is
```
F(d^{-1} x/m,d^{-1} y/m),    F(s,t) = (1+cos(2πs)+cos(2πt))/3 .
```
For one coordinate the exact Fourier transform is the same formula with y=0. This is a distribution over all translated residue classes of that marked coordinate, not just the old test that both coordinates vanish. If conditioning on all three row types being present, total variation changes by O((2/3)^n) and the scaled local mass changes by o(1).

Take n/m²→τ>0 on a phase subsequence with m residue fixed modulo the odd D. Let a be any integer representing m^{-1} mod D on that subsequence. For fixed frequency (x,y), the d-site normalized angle tends modulo 1 to −a(x,y)/d: write d·(d^{-1} mod m)=1+jm with j≡−a mod d. Set G to the lcm of the sizes whose counts grow (empty lcm 1). The limiting Fourier coefficient of the two-coordinate law is
```
exp(−2π²τ(x²+y²)/3) · 1_{G divides x and y}
          · product over fixed d of F(ax/d, ay/d)^(d b_d).
```
The singleton factor tends to the Gaussian. A growing d-factor has limiting absolute value strictly less than one whenever either coordinate is not divisible by d (the constant 1 prevents −1), and when both are divisible it is 1−O_{x,y}(m^{-2}), multiplied over o(m²) sites. This proves convergence in each mode. It also proves the local limit by summable domination: on centered representatives (x,y), |F(x/m,y/m)|≤exp(−c(x²+y²)/m²) for some c>0, by its quadratic expansion at zero and compactness elsewhere. The singleton count is asymptotic to τm². The same arguments with y=0 give the translated one-dimensional heat profile: m times each probability, evaluated at residues divided by m, converges uniformly to the corresponding Fourier series. The offset registration is in the normalized coordinates; no such read is implied after forgetting that registration.

## Exact inverse and alias

On the axis the fixed factors are positive. Therefore the least positive surviving frequency is exactly G. On the surviving axis write x=G s. After dividing out the Gaussian and taking the log, the remaining periodic function of integer s is
```
sum c_{k,p} log((2+cos(2π p s/k))/3),
k = d/gcd(d,G),     p = ± a G/gcd(d,G) mod k,
c_{k,p} = sum of d b_d over the fixed sizes in that class .
```
Terms k=1 vanish. The indexing phase p is a unit taken up to sign. These c's are uniquely identifiable. To see this, compare two putative finite expressions and take their difference. By using the lcm of their candidate k's as the Fourier period, no period k' term contributes to a primitive frequency u/k unless k divides k'. Choose a maximal k in the nonzero difference for divisibility. With ρ=2−√3 the logarithm equals a constant plus
```
sum over j≥1 of [(-1)^(j+1)ρ^j/j]
       · (exp(2π i j p s/k)+exp(−2π i j p s/k)).
```
The first harmonics at the primitive signed residues contribute ρ times the vector of difference coefficients (identify a residue and its negative). At each primitive residue, every j≥2 either contributes nothing or selects precisely one coefficient: j has to be a unit modulo k, and k is odd ≥3. Total remaining sup norm is at most Σ_{j≥2}ρ^j/j times the maximum absolute difference coefficient, strictly less than ρ times it. Choose the residue where the coefficient is largest. Its Fourier coefficient cannot vanish, a contradiction. This also gives a constructive descending solve given a period, with diagonal dominance in each primitive block. With G=1, k=d and the weights give b_d. The proof recovers the invariant, not a numerical conditioning bound for extracting high heat frequencies from noisy samples.

The same reduced (k,p) controls both coordinates on the support x,y∈Gℤ, so these are the *entire* invariants of the limiting translated square law at a fixed known τ and phase convention. For example, take growing sizes 3 and 5 (G=15). Five fixed 9-blocks and one fixed 45-block give exactly the same limit at every matched dyadic phase: both have reduced conductor 3; their phases are 5a and a, equal up to sign mod 3; their fixed weights are both 45. This is an actual alias even with the whole two-dimensional profile. Any fixed d dividing G is entirely invisible. In contrast, if there are no growing blocks, neither actual block locations nor interior regular tournaments are recovered, but all nonsingleton sizes and counts are.

## Archive transfer and next test

The October [difference-family archive](https://github.com/eliottcassidy2000/math/blob/88e05efe1afc7eb10297bc28e88240e198c3bacc/05-knowledge/results/difference_families_20261004.md) distinguishes splice from radix subdivision and keeps a coordinate lost by projection. Here the compositional bookkeeper is instead the product of independent row characteristic functions. The related [Bose–Ray-Chaudhuri primary report](https://paperzz.com/doc/7419093/r.c.-bose-and-d.k.-raychaudhuri;--1959-on-a-class-of-erro...), lemma 2 and section 4, recovers short support from odd field moments: Newton identities force either a zero product of roots or a repeated-root square. The transferable move is to isolate a leading frequency before interpreting the remaining information. This proof uses a different mechanism, primitive characters plus a convergent tail dominated by their first harmonic. Neither the binary code bound nor the archive's Collatz guard transfers to this heat law. The natural remaining question is whether *untranslated scalar returns* at all critical times suffice to separate the reduced terms without the marked coordinate. Their radial shells combine several coefficients.

[Replay](https://github.com/eliottcassidy2000/math/blob/c8d28ce0b577856c45a4e3febfa36428eff85bab/05-knowledge/results/replays/sparse_tournament_heat_mark_inverse.mjs): 113 exact kernel rows, 280 Fourier comparisons against integer path-count DP, 1,690 alias checks across dyadic phases, and 1,003 primitive-harmonic checks.
