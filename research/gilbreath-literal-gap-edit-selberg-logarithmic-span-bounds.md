# Literal gap matches impose a logarithmic span tax on actual prime collars

Let a block of L consecutive prime gaps have full span S. Fix a reference half-gap a>0 and count U gaps that are exactly 2a. Then, uniformly in the starting prime,
```
U ≪_a (S+1)/log²(2+S).
```
In particular, **any fixed positive proportion of untouched gaps** implies S/L ≫_a log²(2+L), not just divergence of the mean in the near-minimum parity-edit regime. This does not impose a bound on L without a separate span upper bound, and it is a *lower* bound on mean gap, in the opposite direction from Cramér's upper-bound target.

There is a higher-order version. For fixed k≥1, let U_k count starts of k consecutive gaps all equal to 2a, or more generally of a prescribed fixed gap word of length k. For every such word,
```
U_k ≪_(word) (S+1)/log^(k+1)(2+S).
```
Each edit destroys at most k potential starts of the constant reference word, so if E gaps differ from 2a then U_k≥max(0,L−k+1−kE). Thus for any fixed edit margin E/L≤1/k−ε one has S/L ≫_(a,k,ε) log^(k+1)(2+L). If the word covers all residues modulo a small prime, there are only boundedly many possible starts and the asserted bound is trivial. For a=1 or 2 already k=2 is in this inadmissible regime by mod 3, so the strongest useful exponent for near-minimal edits there is two, not three.

## Interval sieve input and application

For a fixed word let H={0,h₁,…,h_k} be its distinct cumulative full offsets. Every counted start is an integer x in an interval of length S+1 with every x+h prime. The count may disregard consecutivity, since that only discards starts. In the admissible case put r=k+1 and let ρ(p) be the number of residue classes ruled out at p, so ρ(p)=r for all but the finitely many primes dividing differences h_i−h_j. For squarefree d, the number of forbidden-class hits in the interval is (S+1)ρ(d)/d+O(ρ(d)), uniformly in the location by CRT. The standard quadratic Selberg upper-bound sieve therefore applies in dimension r. See [Montgomery and Vaughan, Ch. 3, Theorem 3.10 and the preceding quadratic-weight calculation](https://doi.org/10.1017/CBO9780511618314.005) for the uniform translated-interval version in the twin case.

For completeness, at weight cutoff z=(S+1)^(1/10) the quadratic main term is (S+1)/G(z), where G sums ∏ρ(p)/(p−ρ(p)) over squarefree d≤z. The ordinary Selberg weights are bounded in absolute value by ∏_(p|d)(1−ρ(p)/p)^−1, hence by a fixed polylogarithm in z. Expanding the quadratic, sum the endpoint error using ρ(lcm(d,e))≤ρ(d)ρ(e) and ρ(d)≤r^ω(d); this gives O_H(z²(log z)^O(r)), below the claimed scale. To see G(z)≫_H(log z)^r, keep only prime factors p≤z^c for a sufficiently small fixed c. In the untruncated Euler product, independently include each such p with probability ρ(p)/p. Then the expected log d is O_r(c log z), so at least half its mass has d≤z. The Euler product is ≍_H(log z)^r by Mertens. Possible prime tuples using an entry ≤z contribute at most rz exceptions. Enlarging constants covers bounded S.

The count of matching starts preserves the literal gap, not merely its parity. The block edit inequality uses fixed physical addresses, and the interval sieve keeps the span available to all starts instead of giving each its own independent window. Those are respectively the distinctions in the [parity-versus-height shelf](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-omission-scan-binary-tail-and-parity-preserving-repair.md), the [marked Pascal guards](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-parity-guards-as-dual-pascal-words.md), and the [two-offset finite wheel span tax](https://github.com/eliottcassidy2000/math/blob/1eab782e9fc9835528e75065e268116a6c86bfb4/research/gilbreath-parity-tail-edit-minimal-wheel-span-tax.md). Neither the sieve nor this application proves a uniform bound on the length of parity runs or on divisibility runs in the unsigned fold.
