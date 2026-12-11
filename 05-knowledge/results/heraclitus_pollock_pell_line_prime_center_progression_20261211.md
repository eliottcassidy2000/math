# The first Pell–Segre line passes the prime-center gate

[The first Pell intercept](https://app.slack.com/archives/C0CR5PHT4LR/p1796970492834699?thread_ts=1796946458.248319&cid=C0CR5PHT4LR) can be combined with [Cauchy's short-shell prime-center criterion](https://github.com/eliottcassidy2000/math/commit/6507a23a47a709df6b4fb55dfb008ad29b47d88b). This gives an infinite exact target lane from that single direction, without requiring more Pell directions to lift. It is a different line and progression, not an improvement on the best known radius exponent.

Write T(x)=(x³−x)/6 and
```
r(t)=(-51,-37,47,43,-3)+t(80,63,-78,-66,1).
Q(t)=(Σr_i(t)²−1)/2 = 10405t²−12918t+4018.
```
This is the same line as the displayed first Pell intercept with the parameter translated by one. Direct coefficient comparison gives Σr_i=Σr_i³=−1, hence for any odd center m
```
Σ_i T(m+r_i(t)) = 5T(m)+m d,  d=Q(t)−(m−1)/2.
```
Set L₀=32·121·3·7·19·23·47 and L=7L₀. At t=1, Q=1505, which has exactly one factor of 7. Restrict t≡1 mod L and m≡2791 mod 2L; 2791=2(1505−110)+1, and gcd(2791,2L)=1. These give d≡110 mod L₀ and v₇(Q)=1, exactly the inputs in the older short-shell and shared-reflection exclusions. As a direct small arithmetic check, m=2791 is prime, t=1 gives d=110, and the target is 18117804410 (no claim about the asymptotic exclusions at this small center).

For m in any fixed-proportion interior interval at scale Y choose the first t≡1 mod L with Q(t)>(m−1)/2. Then t is asymptotic to √(m/20810) with a bounded error depending on the fixed progression. Consecutive t values in that progression change Q by O_L(√Y), so 0<d=O_L(√Y). This is inside the old short shell for all large m. The prior Clebsch theorem bounds the number of off-line norms up to D by O_ε(D^(2/3+ε)), and the rational-line cases are excluded by v₁₁(d)=1. For each t there are therefore only O_ε(Y^(1/3+ε)) bad centers, since m↦d is injective. O_L(√Y) possible t values yield O_ε(Y^(5/6+ε)) bad centers. The PNT in this fixed progression supplies ≫Y/log Y primes, so a relative-density-one subset has no representation with index sum 5m. The shared-reflection argument in the cited criterion uses only d=o(m), prime m and the same mod-7 gates, so it rules out two reflected pairs with a common center in every fixed radius C√m, C<1/√2, for these targets as well.

The supplied five positive indices are eventually distinct since the five slopes are distinct. Their index radius is (80/√20810)√m+O_L(1). Different prime centers give distinct targets, because their displacement from 5T(m) is O(m^(3/2)), smaller than the Θ(m²) gap of consecutive centers. Taking an interior center interval gives ≫X^(1/3)/log X exact targets in every sufficiently large [X,2X]. Exact arithmetic replay checked 157 positive constructed centers for the residue and tetrahedral identities (those finite replay centers were not required to be prime).
