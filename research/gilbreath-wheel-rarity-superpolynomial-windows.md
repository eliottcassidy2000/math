# The wheel rarity law in all superpolynomial windows, and a CRT gap below

The [short-window completion proof](https://github.com/eliottcassidy2000/math/blob/469abc3f06beafe9611c51fe54035e800a6c11a1/research/gilbreath-wheel-repair-rarity-in-short-windows.md) already improves on the full period. Truncating at a sieve level instead of completing all squarefree divisors reduces the sufficient window scale further.

Fix the quadratic F and the r distinct irreducible offsets of [Littlewood's wheel model](https://github.com/eliottcassidy2000/math/blob/d192c7dec7dbfeed3df309f19ae23847ad55c0a1/research/littlewood-gilbreath-growing-wheel-repair-count-law.md), with its same fixed exclusions of bad primes. Let X_z(i) count offsets surviving every good prime p≤z. For every fixed 1≤j≤r, uniformly in all intervals I of H consecutive integers such that log H/log z tends to infinity,
```
#{i in I : X_z(i)=j} ∼ H (sum_(|J|=j) C_J)/(log z)^j.
```
In particular H=z^(log log log z) eventually suffices. For a sufficiently large fixed C, H=z^C gives the same finite Euler product with uniform relative error O_F,E(exp(−C+o(1)))+o(1), not an asymptotic with a vanishing first term. At much shorter lengths there are unconditional empty windows: for every fixed η>0 and z large enough some window of length floor((1/2−η)z/(r log z)) has no surviving offset at any index.

## Proof in a movable window

For a nonempty subset J of k offsets let ρ_p count the forbidden roots of the product of F+e over J. On tested primes these sets are disjoint, so ρ_p≤2k, and primes excluded from the wheel have ρ_p=0. Put g(p)=ρ_p/p; extend multiplicatively on squarefree d. CRT gives
```
#{i in I : d divides prod_(e in J)(F(i)+e)}
       = H g(d) + O(ρ(d)),      ρ(d)=prod_(p|d)ρ_p,
```
for divisors supported on tested primes, independent of the translate of I. This is a truncated level statement, not a claim about distribution of primes.

The local product has dimension k: the Mertens argument in Littlewood's proof gives V_J(w)=prod_(p≤w)(1−g(p))∼C_J/(log w)^k. Hence V_J(w)/V_J(z)≤K_J(log z/log w)^k uniformly for 2≤w≤z, enlarging K_J to cover bounded w and endpoint conventions. Apply the [fundamental lemma in Tao–Teräväinen, Lemma 5.1](https://content.ems.press/assets/public/full-texts/serials/jems/27/4/13625437/online/10.4171-jems-1404.pdf#page=18) to the sequence of polynomial product values with their multiplicities among indices of I (signs or zero values are allowed). Take the cutoff parameter z+1/2 if z is an integer so all primes up to it are tested; changing z by a bounded amount in the asymptotic scale is harmless. Set D=H/(log H)^(3k+3) and s=log D/log z. For all sufficiently large s it gives H V_J(z)(1+O_F,E(e^(−s))) plus O(∑_(d≤D)ρ(d)). On squarefree d, ρ(d)≤τ_(2k)(d), and summing that divisor function costs O_k(D(1+log D)^(2k−1)), by counting ordered products. This is O(H/(log H)^(k+4)), negligible relative to H V_J(z). No part of the error depends on the starting index of I.

This proves the joint count for any fixed subset and all these intervals. Summing over j-subsets measures the j-th binomial moment, and the total contribution of larger survivor sets is O(H/(log z)^(j+1)) using the same estimate on the j+1 subsets. The fixed-power assertion holds for the exact-j count as well, by taking C large enough for all needed dimensions.

## A gap of order z/log z is unavoidable somewhere

Each irreducible F+e has a nonprincipal discriminant character. The prime number theorem for fixed progressions gives (1/2+o(1))z/log z tested primes with a root for each offset. For every pair (window index j, offset e), choose a **different** one of these splitting primes. Greedy assignment succeeds because the total number of requests is at most (1/2−η)z/log z. Pick one root r_(j,e) at the assigned prime p_(j,e), and impose the congruence x≡r_(j,e)−j mod p_(j,e) on the start of the window. Distinct primes allow CRT. Every offset then fails at every index in the window. Shift the resulting start by any large positive multiple of the product if needed. Thus the uniform positive asymptotic cannot hold on all windows of that length.

These are uniform counts or obstructions for polynomial values avoiding a finite prime wheel, not consecutive-prime or Gilbreath estimates.
