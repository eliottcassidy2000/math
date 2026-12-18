# Coprime and equal two-star clocks have different entropy laws

The [two-star one-extra-cover polynomial](https://github.com/eliottcassidy2000/math/blob/bd273f672a1f04a3e7a14257cd25bcb62771ce49/research/singleton-two-star-one-extra-cover-fiber-polynomial.md) gives exact cover counts at fixed gap residues. It also gives an asymptotic distribution of the log of that count, not just records at a few named residues. Let a,b be the two majority leaf counts, P=a+b+2 the total probes, and let M(k) count labeled optimal covers at a gap. Sample k uniformly over the gap residues in a full stabilized period. Use natural logarithms and write h(u)=−u log u−(1−u)log(1−u).

* If gcd(a−1,b−1)=1, both a,b→∞ and a/(a+b)→ρ, then (log M)/P converges in law to ρ h(U)+(1−ρ) h(V), with U,V independent uniform on [0,1].
* If a=b=m→∞, then (log M)/P instead converges to h(U) for a single uniform U. The equal sizes force a correlation in the two leaf inventories, even at near-equal ratios also realized by coprime stars.

The mean in both regimes is 1/2. The variance in the coprime case is (ρ²+(1−ρ)²)(7/12−π²/18), while in the equal case it is 7/12−π²/18. Thus at ρ=1/2 the equal-star limiting variance is twice the coprime one.

## The count and its two different lattice samplers

Put Q=ab−1 and g=gcd(a−1,b−1). The exact-level period is Q/g by the [two-star cost law](https://github.com/eliottcassidy2000/math/blob/2413bf32d945e50a20fb92ba7078f88eea42fae4/research/singleton-two-star-period-extremizers-one-bit-defect.md). For the one-extra witnesses in a stabilized residue write u_0=(1−(a−1)k) mod Q, in [0,Q). On one heavy shore the leaf parameters i,j satisfy 0≤i≤a, 0≤j≤b and i+a j≡u_0 (mod Q), and give binomial multiplicity binom(a,i)binom(b,j). The other heavy shore contributes the same count: interchange the choices of raised or lowered leaves by (i,j)↦(a−i,b−j), which changes i+a j to Q+a+1−(i+a j) and hence matches its opposite congruence. In a sufficiently late full period the center nonnegativity conditions do not remove any of these bounded parameter choices. Equivalently twice the class coefficient of (1+z)^a(1+z^a)^b modulo z^Q−1 gives the count. The stabilized count formula was checked for 1,872 cases with a,b between 2 and 9.

For g=1, u_0 is uniform on all residues except one, due to the exclusion of exact-cost levels. For u_0>a+1 and u_0 not divisible by a, there is exactly one parameter pair on each heavy shore:
```
i=u_0 mod a, j=floor(u_0/a),   M(k)=2 binom(a,i) binom(b,j).
```
The other residues are O(a+b) out of Q. The full a-by-b grid of (i,j) is uniform up to one omitted endpoint when u_0 ranges over the Q residues, so (i/a,j/b) tends jointly to independent uniforms. The uniform estimate log binom(m,j)=m h(j/m)+O(log(m+1)) proves the first claim, including convergence of moments because log M/P is uniformly bounded (the formula counts at most twice all binary leaf subsets).

For a=b=m, period m+1, the residues are u_0=1+(m−1)J with J=−k mod (m+1), and none wrap for m≥3. Gap levels exclude J=0. For all but O(1) of J=1,…,m, division by m gives j=J−1 and i=m+1−J; hence i+j=m. The two binomial factors are equal and converge at the same continuous entropy argument. This proves the second claim. Finally ∫_0^1 h(u)du=1/2 and ∫_0^1 h(u)^2du=5/6−π²/18, by integrating x²log²x and the mixed beta derivative ∫ x(1−x)log x log(1−x) dx.

The denominator by itself is not a witness distribution. The distinction is an exact lattice sampler on the two shore counts, analogous to retaining the carried digit in an Armstrong chart, not a connection between actual prime gaps and verifier defects. These are entropy laws of labeled multiplicity-vector counts across level residues, not of ordered read transcripts.
