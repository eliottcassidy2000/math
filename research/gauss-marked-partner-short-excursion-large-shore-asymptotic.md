# Fixed-duration excursions at large shore size: the named bit is almost optimal but misses a first-order term

Use the [two-shore matching walk](https://github.com/eliottcassidy2000/math/blob/761dcd18071dcf0cdeb1c4809dc62b4a56c10f93/research/fus-two-shore-matching-nine-clock-joint-law.md) with m tags on each shore. From a clean matching, condition on exactly ell≥1 mixed states before the next clean return, with ell fixed and m growing. Let M be the number of original partners moved by the relative return.

**Theorem.** M≤2ell deterministically. With conditional probability 1−O_ell(1/m), its distribution is an equal choice of 2ell−2 and 2ell. Consequently, for a specified marked partner the TV gap from its uniform-permutation read is
```
1−2ell/m+O_ell(m^-2).
```
The full excursion has TV gap at least
```
1−(2ell+1)/(m−2ell)!      (m≥2ell),
```
so the optimal-minus-one-named-bit gap is 2ell/m+O_ell(m^-2). This is complementary to the [exact four-tag duration-averaged boundary](https://github.com/eliottcassidy2000/math/blob/bd5a0a6b7d6777e060d190608bdfca2579e4864d/research/gauss-four-tag-excursion-exact-optimal-partner-observer.md): fixed duration here is essential.

## Proof

Before the final switch there have been ell changes of two pairs. Each change can newly touch at most two original pairs: any original pair whose labels were untouched is still a physical matched edge. The final switch uses two within-shore edges, whose labels have already been touched. Thus at most 2ell original labels on a shore can change partners.

After entry the defect count k=number of internal pairs per shore starts at 1. From any stratum it has downward switch probability 2k²/[m(m−1)], and along a fixed ell trajectory k is bounded by ell. A return using a visit to k≥2 needs at least two specified downward steps, including the terminal step. A union bound over their possible positions gives O_ell(m^-4) before conditioning on the duration. In contrast, paths staying at k=1 through ell−1 intermediate switches, then going straight down, have probability bounded below by c_ell m^-2: on each intermediate step one can swap two clean partners with probability binom(m−2,2)/[m(m−1)]→1/2. Therefore conditional visits to k≥2 have probability O_ell(m^-2).

While staying at k=1, the dominant type of nonterminal switch swaps two entire clean partners. Switches involving either internal edge have count only O(m) out of Θ(m²) within-stratum choices. Excluding the O(ell) clean edges touched earlier also removes only O_ell(m) choices. The fixed-duration conditioning, given that the path stays at k=1 through the intermediate steps, is uniform over those within-stratum neighbors at each step because all these degrees and exit counts are constant. Thus except on an O_ell(1/m) conditional event, the intermediate switches are ell−1 disjoint transpositions on tags outside the initial internal pair. On the last switch the two equally likely repairs of the initial internal pair either restore it or transpose it, independently of these intermediate labels. This yields the claimed two-point law and mean 2ell−1+O_ell(1/m).

By exchangeability the original named partner survives with probability 1−E[M]/m; uniform survival is 1/m. For the full law use the event M≤2ell, certain under the excursion: under uniform the number of permutations with exactly j moved labels is at most binom(m,j)j!, so its probability is at most the displayed factorial term. The argument uses the switch trajectory, not just the shore birth–death marginal, and does not assert a mixing theorem for ell growing with m.
