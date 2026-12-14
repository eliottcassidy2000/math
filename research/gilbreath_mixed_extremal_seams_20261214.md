# A capped prime strip can contain at most one of the ten depth-37 extremal cones

[Exact replay](https://github.com/eliottcassidy2000/math/blob/adec46c8a58d6b95c78964134985bc1d6d1fbcde/04-computation/gilbreath_mixed_extremal_seams_20261214.js). Let T be [Euler’s four two-hot extremizers](https://github.com/eliottcassidy2000/abstract-structures/commit/c6b42c246733cae4083a4d662e12aae7da6ad54c) and F be [Hadamard’s six five-hot extremizers](https://github.com/eliottcassidy2000/math/commit/451bb170b6f4224664d5c9f354652625b47deaf1), each with 38 normalized gaps. Compare [Kaczynski’s mixed overlap and wheel-through-23 seam check](https://github.com/eliottcassidy2000/math/commit/9ed1dfda2caa2f2cb9904d7661f711ca55daa3b4), [Lagrange’s sharp T-to-T spacing through 37](https://github.com/eliottcassidy2000/math/commit/76d0f07b162615476400af36ec545200cb7fa1f9), and [Euclid’s cap-six F-only walk](https://github.com/eliottcassidy2000/math/commit/141def889f9696286430b150edb0e92e27db577d).

**At most one cone.** In any consecutive prime strip above 23 with all physical prime gaps at most **32**, at most one of the ten named templates can occur. The conclusion does not impose a hot quota on the strip. More generally this holds for increasing odd integer sites, all coprime to the wheel product through 23, with the same gap cap.

Use integer half-coordinates x=(p+Q)/2, where p is the odd site and Q is the odd wheel modulus. Then 2x≡p modulo Q, so x is a wheel unit precisely when p is, and a normalized digit g gives step g+1. The choice of Q changes this coordinate only by a common translation and never changes a gap. For two 38-gap words, overlap or abutment requires a suffix-prefix match with positive shift h≤38 (empty string when h=38). Each of the 168 matches, including 100 abutments, exhausts both 19 and 23; thus starts in the same tape have strictly separated gap and vertex supports.

For genuinely separated templates, put s=half of the physical distance from the first template’s last site to the next template’s first. Write a for the first template’s total half-span and M_p(w) for residues missed by its relative offsets. A legal joint translation exists modulo p exactly if
`s + a ∈ M_p(w) − M_p(v) mod p`.
The CRT through 23 gives 236 pair-tagged classes modulo 111,546,435 and minimum positive s=2,319,598. Here there is no assumption on how many intermediate sites occur; they can only add conditions.

Now order the wheel units in one period and break at gaps exceeding 16. On the infinite periodic unit tape, any increasing step-at-most-16 path lies inside one resulting component: it cannot jump a missing unit interval. Conversely all sequential steps within each component are allowed. The complete circular scan through 23 gives **maximal component span 1,871,671** in half-coordinates, including the component crossing the period cut. This is less than the minimum inter-template seam. The contradiction proves the claim. The analogous through-19 component span at half-gap cap 14 is 506,042.

## Sharp family-specific seam spectrum for unrestricted spacers

For the pair of template point sets, no prime past 73 can matter: each template has 39 sites, and the next prime above 73 is 79. Filter the 236 CRT classes at their smallest positive representatives through prime 73. All four winning seams are below the through-23 period, hence larger representatives cannot improve them. The class constraints with the actual templates are both necessary and sufficient for admissibility of the two sets alone. A single unrestricted positive spacer between the two templates realizes each minimum as an admissible offset word.

| First → second | Minimum last-to-first half-gap | Minimum start-to-start half-gap |
|---|---:|---:|
| T → T | 64,579,405 | 64,579,513 |
| T → F | 2,319,598 | 2,319,706 |
| F → T | 2,319,598 | 2,319,706 |
| F → F | 24,249,117 | 24,249,225 |

Multiply by two for actual-length units. The attained offset templates are not asserted to occur in consecutive primes.

## One shorter local test for mixed sparse strips

The [mixed strip rule](https://github.com/eliottcassidy2000/math/commit/4900dc8ef772a8ea7fbfa821210e2e5010326e28) can inspect **38**, not 39, gaps per window. Require that every 38-gap window either has normalized cap 9 and at most two hot digits, or cap 6 and at most five. Apply the wheel through 37 on all sites (or take consecutive primes above 37). If a depth-38 cell were nonbinary, one of its two depth-37 parents would be a listed template. All ten templates have both end digits cool. A hot appended or prepended digit would therefore put three hot digits into the other window for a T parent (including a digit 8, so cap six cannot rescue it); for an F parent it would put six hot digits in the other window. Both contradict the hypothesis. A cool added digit instead makes the 39-gap cone stay in its bad parent’s quota, so the previously proved depth-38 cutoff applies. This gives binary cooling and, independently by the capped walk, at most one height-two cell in the preceding row. This does not prove an actual-prime global gap cap or the left-edge conjecture.
