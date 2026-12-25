# Exponentially many close-root fresh joins at every late admissible cooling phase

25 December 2026. Strengthens [Bennett's unrestricted cooling exponent lattice](https://github.com/eliottcassidy2000/each-problem/commit/786376c6a853d04e53c7990b51fc65e370ec5a07) and the [single-halving displacement-four construction](https://github.com/eliottcassidy2000/math/commit/00ab08fbcb74354fbfb390206b7bdee5fb63eaf2). This is a counting result about actual eligible CRT progressions, not merely distinct symbolic log schedules.

Take the 34-step/22-odd founder (final slope R0=3^22/2^34). Use the established displacement-four strict-prefix expanding E19/12 collar and co-ballot contracting C27/17 collar:
    E_left=1111101001101110100
    E_right=1101111111000101010
    C_left=111110100101111111011010000
    C_right=110111111110001111100010010
The two translation-preserving pairs satisfy c_right−c_left=4(P−Q). E has every nonempty prefix slope >1. C has every proper prefix slope greater than its own final slope <1. These are the [19-step](https://app.slack.com/archives/C0CR5PHT4LR/p1798234890034459) and [27-step](https://app.slack.com/archives/C0CR5PHT4LR/p1798234955839929) peer collars.

For total length k and odd count a put
    m=27a−17k−16,   n=12k−19a+10.
The determinant of the two collar vectors is −1; these are the unique integer counts with k=34+19m+27n, a=22+12m+17n. For every sufficiently large k for which some integer a has
    R0 < 3^a/2^k < 2,
both m,n are positive. Indeed when a/k→ρ=log_3 2, m/k→u=27ρ−17>0 and n/k→v=12−19ρ>0. The admissible k have natural density log_3(2/R0)≈0.082541375 by equidistribution of k log_3 2: there is at most one a in the interval (k log_3 2 + log_3 R0, (k+1)log_3 2). The strict inequalities avoid any endpoint convention except density-zero ambiguities.

## Cyclic rotation creates exponentially many admissible prefix schedules

For each such (k,a), form every sequence of m E-collars and n C-collars. Its cumulative homogeneous log increment has positive total, since full slope exceeds R0. The two nonzero increments have irrational ratio by 2,3 multiplicative independence. For each cyclic orbit of these sequences, rotate just after the unique minimum of partial sums before the last increment. Every nonempty partial sum of that rotation is strictly positive (wrapping adds the strictly positive total). Thus at least
    binom(m+n,m)/(m+n)
distinct collar sequences have all their boundary slopes strictly above one. At every internal prefix the same holds: an E prefix rises from the preceding boundary, and a C prefix lies above the following boundary. Appending the founder retains strict prefix ascent; both arms have the same common slope in (R0,2), literal root displacement four, and opposite terminal bits. The earlier affine/CRT test therefore gives a fresh common join and first drop at one next halving for every sufficiently large seam in each corresponding CRT class.

Distinct collar sequences really are distinct parity words. The two left collar words disagree before the shorter ends (first eleven bits are 11111010011 versus 11111010010), so they form a prefix-free two-word code. Remove the fixed final founder and decode left collars greedily; no symbolic multiplicity is double-counted.

## Convert symbolic diversity into distinct residue progressions

For each strict-prefix word w of length k with a odd bits, its intercept C_w satisfies
    0 < C_w/3^a = Σ_(odd positions j) 2^j/3^(A_(j+1)) ≤ a/3.
The first summand is 1/3 and each later summand is <1/3 because the prefix immediately before it has slope >1. (Every such word starts odd.) For fixed k,a, different legal words have different intercepts: if C_w=C_v, choose a common eligible exit by the usual prime-power congruence; their incoming root is identical and deterministic parity forces w=v. Equivalently C_w mod 2^k fixes its entrance residue and hence its word.

Thus at most floor(a/3)+1 of these distinct intercepts share any residue modulo 3^a. The even seam residue modulo 2·3^a is uniquely determined by C_w mod3^a, since Q=2^k is invertible modulo3^a. Therefore **the number of distinct fresh-join CRT progressions at this fixed phase is at least**
    binom(m+n,m) / ((m+n)(floor(a/3)+1)).
Every such progression contains infinitely many positive integer root pairs, separated by exactly four, satisfying the intended synchronized one-halving first-drop property. The formal counting of legal schedules is converted to a count of actually different physical endpoint classes, not just distinct word descriptions of possibly identical seams.

By Stirling, this lower bound is
    2^((γ−o(1))k),    γ=(u+v) H_2(u/(u+v))
      ≈0.0392204172,
along every sufficiently large admissible length k. Here u≈0.0351033464, v≈0.0123346821. This is a positive exponential lower bound on the multiplicity of such close-root joins at each phase, not a density-one result for all positive roots; the full endpoint modulus still grows roughly as 2^k.

## Structural dictionary

The [exact phase lattice](https://github.com/eliottcassidy2000/math/commit/1cae144c6aad91390fb8a868eccdef81af5456c6) priced individual near-wall exponent pairs. The determinant-one bank fills every late admissible order; cyclic rotation then supplies actual multiplicity. The [entropy necessary budget](https://github.com/eliottcassidy2000/math/commit/5442aba1b05b926ef620517835007110de0b4dce) explains why a large collection of finite words still does not imply a single positive infinite itinerary. Finally the [marked affine projector](https://github.com/eliottcassidy2000/math/commit/0b7b4dda5f6fb25cc000a18184ad22dde16ed81f) distinguishes the exponentially many intercept receipts at their common homogeneous slope. This makes the abstract cycle-rotation/composition count a physical CRT-family count.

No statement is made that arbitrary roots descend, or that the exponentially many families exhaust the possible synchronized ascents.
