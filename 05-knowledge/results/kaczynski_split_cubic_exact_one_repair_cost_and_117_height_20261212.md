# The uniform one-repair cost is a power times a logarithm

2026-12-12. Continue [Hadamard's smooth split-cubic menu and one-repair comparison](hadamard_erdos1192_split_cubic_smooth_prime_power_menu_20261212.md), [Euler's compressed digit bank](https://app.slack.com/archives/C0CR5PHT4LR/p1797048527536539), and [his improved lower power](https://app.slack.com/archives/C0CR5PHT4LR/p1797048544626689).

**Theorem.** For all sufficiently large split primes p and all a≥2, the minimum number of vertical shifts in a complete split-cubic translate cover modulo p^a with at most one off-axis shift is
```
             Θ( p^floor((a−1)/3) log p ),
```
with absolute uniform constants. Menus can depend on p and a; singular witnesses are allowed. The logarithm in the upper construction is necessary, not a first-moment artifact. With two off-axis shifts a fixed O(log p) vertical menu works at all exponents.

## Digit cover lemma

Let Q₀ contain zero and all nonzero squares in F_p. Covering F_p by translations of σQ₀ for a fixed unit σ costs Ω(log p) shifts, uniformly in σ. For distinct d_1,...,d_k, expand
```
 2^(-k) Σ_x ∏_i [1−χ((x−d_i)/σ)] .
```
Outside the k zeros this counts precisely the uncovered points, with O(k) discrepancy at the zeros. Each nonempty subset gives a quadratic character sum of a squarefree product of distinct linear terms, so [Weil's bound](https://doi.org/10.1073/pnas.34.5.204) gives error O(k√p) after the normalized expansion, and the empty term is p/2^k. Thus any k≤(1/(2 log 2)−ε)log p fails for large p. Conversely one O(log p) digit menu covers both nonzero square classes (without zero), by a union bound on the 2p tests for uniform random shifts: each single test has miss fraction (p+1)/(2p).

## Lower bound: almost every missing prefix demands its own Paley cover

Work in (s,r,C) with r=(3t−s²)/2, C=3c and equation C=(s²+r)u+s v², uv=r. Write the lower coordinates of the off-axis *source at the target origin* as (s₀,r₀); its height translation is constant. With no off-axis shift the exact origin requires p^a vertical shifts.

If the off-axis source slice fails to be onto modulo p, the target origin alone leaves at least p^(a−1) heights, each needing a separate vertical shift. Otherwise the classification forces s₀ to be a unit and r₀≡0 mod p. Put h=a−1, j=floor(h/3).

If v_p(r₀)=h₀<h, the target origin again suffices. In its repair frame the two terms of C have valuations i and 2(h₀−i). If 3 does not divide h₀, the repair misses the entire zero class modulo p^ceil(2h₀/3). If h₀=3b, the valuation tie is the only route to heights divisible by p^(2b). On that tie, dividing by p^(2b) reduces the repair to an ordinary three-sheet image over F_p, missing at least a fixed positive fraction of the p digits. Thus in both cases the number of missing heights at the origin is at least a constant times p^(a−ceil(2h₀/3)). Since h₀≤a−2 this is at least a constant times p^(j+1), more than needed.

It remains that r₀ is divisible by p^h, including zero. Choose a unit σ so the target lower slice
```
      s = p^h σ,   r=0    (mod p^a)
```
has repair source r' = r₀−s s₀ of valuation exactly h. This excludes at most one possible nonzero residue of σ, and s'=s+s₀ is a unit. The formula for r' follows by translating (s,t) before changing coordinates to r. In the **vertical** frame s²=0 mod p^a and r=0, so the entire vertical image in that fiber is exactly p^h σQ₀: choose u=0 to realize every allowed v². In particular a vertical shift touches just one height prefix modulo p^h.

In the **repair** frame the valuation argument again applies, with h in place of h₀. If 3∤h the translated zero class modulo p^ceil(2h/3) is completely missed, hence p^j entire prefixes modulo p^h are missed. If h=3j, the tied three-sheet image misses at least cp digits at depth 2j+1, with absolute c>0; since j≥1 this depth is at most h. It leaves at least cp·p^(h−2j−1)=cp^j whole prefixes modulo p^h uncovered. On *each* such prefix all p possible final digits must be supplied by its own vertical shifts. The digit lemma forces Ω(log p) shifts per prefix. This yields the claimed product lower bound even with a menu redesigned at each depth.

## Upper bound: one bank per valuation level, with a two-color final digit menu

Keep the usual O(log p) smooth vertical menu off the origin class modulo p and a single repair from (s₀,r₀)=(1,0) with zero height shift. For a target in the origin class, let h=min(v_p(s),v_p(r)), truncated at a. When h=a take s=r=0, whose repair is onto (r'=0). Otherwise the repair has r'=r−s of valuation ≥h. If r'=0 at the working precision, use that onto slice. Any requested height of valuation i<2h/3 lifts directly by setting u=p^i U and v=r'/u in the repair: after division by p^i the equation has a unit linear term in U and its other term vanishes mod p. Thus potential holes are divisible by p^ceil(2h/3).

Meanwhile the original slice contains all lifts of a complete nonzero digit class or of a complete nonzero square class at scale p^h. If v_p(r)≤v_p(s), choose u a unit: the reduced scaled equation is linear with unit coefficient. If v_p(s)<v_p(r), choose v a unit: the scaled equation reduces to a unit times v² and each nonzero square digit has unit derivative. These statements concern full residue balls mod p^(h+1), not just a set of isolated representatives. For each h<a, include every multiple of p^ceil(2h/3) *through precision p^h*, then append a digit from the same two-color covering bank at p^h. Any missing target has a prefix in that menu and can match its next digit in the original slice, with the remaining digits lifted by the scaled unit derivative. The counts sum to
```
 O(log p) · [1 + Σ_(1≤h<a) p^floor(h/3)]
       = O(log p · p^floor((a−1)/3)).
```
Every power occurs at most three times in the sum. This closes the upper and lower bounds uniformly, including the formerly delicate residue a=1 mod 3. Unlike the two-repair construction, these banks depend on depth.

## Companion arithmetic check: a literal one-frame height on the 117 rail

For [Gauss's constant-117 Pell family](gauss_sunrise_nonsquare_pell_rail_constant117_20261212.md), let (117,qu,qv) be the primitive triple and use the notation there: gcd(u,v)=1, uv=13s, 13∤u, gcd(q,117)=1, u+v=9q, s=q²+13. Neither u nor v is divisible by 3, since their sum is divisible by 3 and they are coprime. Thus gcd(117,uv)=13. The primitive sum and lcm are S=9s and L=9q uv=117qs. In particular S divides L. The [one-frame denominator law](kaczynski_sunrise_joint_denominator_and_integer_torsion_20261212.md) therefore yields the exact constructed common denominator
```
         D = 117 (13T−81) √(13T−94).
```
The first positive prime fiber T=563 has that constructed denominator 71,981,910. This is an upper bound on the least height of its positive lifts, not a minimality claim. The formula is compatible with [Hadamard's Gaussian triangle](hadamard_sunrise_gaussian_prime_flow_triangle_20261212.md): prime information is carried through literal factors before the denominator is read. The cubic cover theorem is instead a lower bound on sharing a menu across p-adic digits, not a height estimate for such Pell lifts.
