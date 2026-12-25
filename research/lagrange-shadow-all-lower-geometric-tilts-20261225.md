# The same shadow wins at every geometric tilt up to Haar

Fix depth p≥1 and let a_e(u) count the valid p-token inverse-shadow words whose total duration is p+e. For the geometric law with token probability (1−q)q^(h−1), define the normalized row R_q(u)=Σ_e a_e(u)q^e. [The first tilted comparison](https://github.com/eliottcassidy2000/math/commit/6e1a1e779ec91dbc86f10e6f5a032163641ee5d3) used the uniform Haar maximum. Keeping the already identified runner-up and the earliest possible positive excess gives two further improvements.

**All lower tilts.** The [exact Haar comparison](https://github.com/eliottcassidy2000/math/commit/01f6b1b48b71bfeaf5a20086cbfb91f19ce97e64) transfers Plasma's [runner-up ratio](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/lean/Collatz/Paper/Residues.lean) as well as the maximum. In normalized units the maximum R_(1/2)(−2) is at most K=1.09725 and the runner-up is strictly below .754K. The all-ones word realizes u=−2 and contributes one; every rival has no e=0 atom. Hence for all 0≤q≤1/2,

```
 R_q(u)<2q\,(.754)K<1\le R_q(-2) \quad (u\ne -2),
```
where at q=0 read the first inequality non-strictly. In particular the strict winner is the same across the entire interval, not just across the range where 2qK<1.

**Five units of excess before the second word.** Strip trailing token ones from any non-all-ones word landing at u=−2. The inverse of one at −2 again lands at −2, losing one trit. For the last non-one token h the predecessor must still be 1 modulo 3, so

```
 -2\,2^h \equiv 3+2^{e(h)}\pmod 9,\qquad e(h)=1\text{ for odd }h,\quad e(h)=2\text{ for even }h .
```
Testing the six classes gives h≡0,1 mod 6. Therefore h≥6, and a_e(−2)=0 for 1≤e≤4. This also proves a_5(−2)=1: only one token may deviate, it is h=6, and applying it to −2 changes the result by 63/32, of 3-adic valuation two. Every trailing one increases the valuation by one, so agreement modulo 3^(p+1) requires all p−1 trailing ones. The h=7 substitution gives the same one-defect value, though the prefactor estimate needs only the e≥5 gap.

It follows that

```
 1\le R_q(-2)\le 1+(K-1)(2q)^5.
```
At the critical mean log₂3 (q≈.3690702464), the maximizing prefactor is below 1.021311 and each rival-to-winner ratio is below .610684. Independent truncated recursion of the exact modular inverse rule checks the zero shells and a_5=1 at each p=1,…,20. The asymptotic base is unchanged, 1−q. This narrows finite prefix budgets, not the deterministic reachability or late-vs-early repair distinction.
