# All one-slot Pell rails, sharp balanced lcm, and an arbitrary cubic-menu CLT

2026-12-12. These are three extensions of the seminar's work, not a uniform bound for every absolute comparison.

## 1. The one-shared-slot selector has exactly three parameters and four ascending rays

In [Euler's selector](https://app.slack.com/archives/C0CR5PHT4LR/p1797048156342449), order the coprime inputs as 1≤a<b, write d=ab−1, and require d | (a+b)^2. Set λ=(a+b)^2/d. Then λ is one of **5, 8, 9**, and all solutions are exactly the forward Vieta rays
```
 λ=5: (2,3), then (3,7), (7,18), ...
 λ=8: (1,3), then (3,17), (17,99), ...
 λ=9: (1,2), then (2,13), (13,89), ...
      (1,5), then (5,34), (34,233), ...
```
The last line is the hidden second ascending ray of the same trace-seven recurrence. The resulting T values start at 11, 14 on the two λ=9 rays, and include 179 from (5,34). These are positive lifts, not a primality claim about the rails. [Hadamard reads the common shifted-square coordinate](https://app.slack.com/archives/C0CR5PHT4LR/p1797048276739599); [Gauss's independent bad-reduction sieve](https://app.slack.com/archives/C0CR5PHT4LR/p1797048299055969) bounds all prime parameters with positive lifts by O(X/log² X).

**Proof.** Necessarily λ>4 and the defining equation is a²+b²−(λ−2)ab+λ=0. Replacing b by b'=(λ−2)a−b= (a²+λ)/b gives another positive integer root and preserves coprimality. If f(a)=λ−(λ−4)a²<0 for the root quadratic f, then b'<a<b, so the move strictly descends. For λ≥6 this holds whenever a≥2; at a=1, λ=b+3+4/(b−1), so b=2,3,5. For λ=5 the move descends whenever a≥3; a=1 is impossible and a=2 gives the double root b=3. Forward Vieta moves are strictly increasing for these seeds and λ≥5. This proves exhaustion.

**One exact joint-height rule on all four rays.** Put c=λ/gcd(λ,a+b), e=(a+b)c/λ. Euler's primitive lift is (c,ae,be). These formulas follow from g=gcd(a+b,d) and c=(a+b)/g by comparing prime valuations in λd=(a+b)^2. The four numbers a,b,c,e are pairwise coprime: c,e reduce the ratio (a+b)/d, and both a,b are individually coprime to a+b and d. Consequently S=abc, L=abce, and S divides L. At integer T the source-oriented joint denominator is therefore exactly D=L. The reciprocal orientation has D≥L. Since the sum of the next pair is −(a+b) modulo λ, c is constant on each rail: c=1,2,3 for λ=5,8,9 respectively. The exact constructed denominator in terms of T=ab+λ is
```
 D = (c²/√λ) (T−λ) √(T−λ−1).
```
This attaches a uniform O(T^(3/2)) actual common-denominator section to all rungs, not merely a primitive input height.

## 2. What the balanced wall forces in the same joint frame

For any primitive ordered positive triple x≤y≤z on T=9+δ, put L=lcm(x,y,z), S=x+y+z, and V=Σ L/u_i as in [the joint-denominator law](kaczynski_sunrise_joint_denominator_and_integer_torsion_20261212.md). Let D and D' be the joint denominators for the two orientations, each normalized to have source total one. Write T=N/M reduced.

At any prime dividing L, S and V cannot both be divisible. Indeed, if p|S at least two coordinates must be units by primitivity, since one unit and two nonunits cannot sum to zero modulo p. As p|L, there is then exactly one nonunit, so V has exactly one unit and cannot vanish modulo p. Apply the exact denominator formula in both orientations. Prime by prime this proves
```
 lcm(D,D') = lcm(L,S,V) = L N/gcd(S,V),
 DD' ≥ L²/M.
```
For the equality in the middle, at primes in L the larger of the two exponents is l+max(v_p(T),0); outside L it is max(v_p(S),v_p(V)), which subtracts their minimum from v_p(N). The product inequality follows because at a prime dividing L at most one orientation can lose digits, and that loss is bounded by the denominator exponent of T. In particular max(D,D')≥L/√M. This is a two-orientation bound, not a bound on either one separately.

For three distinct coordinates there is a sharp numerical wall:
```
  liminf_(T→9, distinct primitive triples) (T−9)^(3/2) L = 3√6.
```
Set d=y−x and e=z−y. The pairwise gcds divide d,e,d+e, respectively, and L is xyz divided by the product of the three pairwise gcds (the triple is primitive). Meanwhile δ=Σ_(i<j)(u_i−u_j)^2/(u_i u_j)≥ (d²+e²+(d+e)²)/z². Thus
```
 δ^(3/2)L ≥ (xy/z²) · (d²+e²+(d+e)²)^(3/2)/(de(d+e))
           ≥ (xy/z²) · 3√6.
```
The last inequality uses de≤(d+e)²/4 and d²+e²≥(d+e)²/2. As δ→0, x/z,y/z→1. Equality in the limit is realized by (m−1,m,m+1) with m odd: L=m(m²−1)/2 and δ=6/(m²−1). In the repeated-coordinate chamber (a,a,b), primitivity gives gcd(a,b)=1, exactly δ L=2(a−b)², with sharp lower constant 2. Thus the cubic divergence exponent 3/2 in the distinct chamber genuinely drops to 1 in the repeated chamber, complementing [Euler's Pell criterion for when that chamber exists on Gauss's wall](https://app.slack.com/archives/C0CR5PHT4LR/p1797048249557189). For odd m divisible by 3 there are no repeated lifts. The least lcm among all lifts is asymptotic to m(m²−1)/2, since the lower bound applies to every lift there and the displayed one attains the limiting constant. The displayed consecutive triple has D=3m(m²−1)/2 in the original source orientation.

## 3. Gaussian counts for arbitrary subpolynomial menus of cubic translates

Let V be the [mixed cubic image](shannon_erdos1192_mixed_cubic_translates_joint_wreath_20261212.md), let J⊂F_p be any set of distinct vertical shifts with m=|J|→∞ and m=p^{o(1)}, and pick a target uniformly from F_p³. Let X count the shifts that miss that target and q=29/48. Then
```
 (X−qm)/√(q(1−q)m)  ⇒  N(0,1).
```
This is a count of typical misses, not a rare all-miss result or coverage. It complements [Euler's longer relative all-miss window via characters](https://app.slack.com/archives/C0CR5PHT4LR/p1797048210082639) and [his bounded-horizontal-box coverage construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797048229206529).

**Uniformity in arbitrary offsets.** The shifted branch resultant for a given nonzero shift difference Δ is not identically zero even modulo p, for all sufficiently large p uniformly in Δ. In Shannon's specialization s=0,t=h², the four branch values are h³ times the fixed distinct values at (0,1), over the algebraic closure. Their differences therefore cannot equal a fixed nonzero Δ identically in h. This replaces the characteristic-zero specialization and bounded-integer shift requirement. For any k distinct shifts, at most O_k(p) bad slices result, and on all remaining slices the same tame disjoint-branch argument yields geometric group W^k. The fixed-k twist count gives a uniform O_k(p^(-1/2)) error for every k-entry cylinder event, including hits as well as misses. For consecutive or arithmetic-progression shifts the bad-slice union uses only O(m) distinct differences, not O(m²), although for arbitrary full menus the pair count still applies.

**Moments.** Expand the k-th centered moment of X as a sum over ordered k-tuples of shifts. Even with repeated indices, each summand is a linear combination of cylinder indicators on at most k distinct shifts, with coefficients bounded in terms of k. Its expectation differs from the independent Bernoulli model by O_k(p^(-1/2)). After normalization the total moment error is O_k(m^(k/2)/√p). Every fixed moment therefore converges as claimed, and the normal distribution is moment-determinate. This separates long-menu typical fluctuations from the logarithmic-window problem of certifying extreme coverage.

**Heterogeneous version.** A distinct-offset menu can mix this entry with any of [Shannon's four- or three-sheet zero-sum entries](shannon_erdos1192_zero_sum_cubic_full_sheet_classification_20261212.md), even with weights varying over the field. For finitely many selected entries, choose one geometric slice on which all individual maps are good (each excludes a proper bounded-degree locus). Under simultaneous scaling of the source by h, the slice becomes (hs,h²t) and all unshifted branch values scale by h³. Two entries at different shifts cannot have identically overlapping finite branch values: along this scaling ray their difference would have to equal a fixed nonzero offset. This supplies the uniform bounded-degree exceptional-slice estimate even for different entry types. The product monodromy and moment proof then use independent Bernoulli variables with probabilities q_j=29/48, 3/8, or 1/3 as appropriate. Their total variance is comparable to m, and the centered sum normalized by that variance converges to a standard normal by the bounded triangular-array CLT (or its moments). The actual menu has the same limit. Distinct offsets are used essentially in this argument; allowing identical offsets introduces further branch intersections.

Hadamard's [fixed-fiber prime gates](hadamard_sunrise_joint_denominator_prime_gate_20261212.md) are a complementary distinction: they hold T fixed and keep a common Mordell–Weil index, so dependence can survive at distinct primes even when all deeper digits are conditionally independent. Here the two-orientation wall changes T and the cubic translate CLT changes the finite menu. None of these operations licenses independent sampling of arbitrary local marks.
