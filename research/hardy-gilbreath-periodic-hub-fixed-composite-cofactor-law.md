# Composite hub periods split rational locking into two reads

The [prime-period law](https://github.com/eliottcassidy2000/math/blob/bc0af7b25b06e3f7e9c8e2e31472ef97bfb56ab7/research/littlewood-gilbreath-periodic-hub-exact-dilation-price.md) extends to a fixed cofactor s times a growing prime q. For every fixed s, and every sufficiently large prime q, the exact optimal logarithmic dilation per return for a repeated sq-return schedule is

    κ + C_s/(q−1).

The finite constant C_s is computed by taking the original rational slope groups and splitting each by one additional residue. There is also an exact law κ+C₁/φ(Q) for all sufficiently large periods Q whose prime factors all exceed M=10010, prime or composite.

Here are two examples of the fixed-cofactor law. The column s C_s is the leading surcharge constant per reciprocal of the **actual period length**, so it is the right comparison between different s.

| Alphabet | s | C_s | s C_s |
|---|---:|---:|---:|
| all 108 words | 1 | 1.620900591889 | 1.620900591889 |
| all 108 words | 3 | 0.583208392924 | 1.749625178771 |
| words 0 and 107 | 1 | 8.948971314960 | 8.948971314960 |
| words 0 and 107 | 3 | 2.981692917792 | **8.945078753375** |

Thus tripling the period worsens the normalized surcharge slightly with all words, but **improves** it slightly for the two-letter alphabet. This compares asymptotic constants, not any one short finite period. Admissibility here is endpoint admissibility, not prime-run existence.

## Which coordinates matter

Use divided offsets o and the original M-chambers. Let A=a mod M for a unit a mod sqM, and let b_o=A o mod M. An optional endpoint in a chamber asks for slot a⁻¹(h−t_o) mod sq, with integer t_o=(a o−b_o)/M. Thus two optional offsets use the same slot iff their t residues agree modulo both s and q.

Modulo the large prime q, the original argument applies: away from the finitely many rational slopes all the slots differ, giving the mandatory maximum d(A). At slope n/e reduced modulo q, equality modulo q corresponds to the exact integer equality of e b_o−n o. This holds uniformly once q>2M². To recover equality modulo s, keep the lift u=a mod sM and attach the second key

    (u o−b_o)/M mod s.

One must keep the lift modulo sM, not merely a mod s when s shares factors with M: the division by M occurs before reading the residue. Equality of these two keys is necessary and sufficient for two marks to use the same slot.

For this split grouping compute g(A,u,n/e) exactly as before: the longest interval in a mandatory gap whose interior locked groups each admit a letter avoiding the whole group. Only slopes from pairs in a chosen longest mandatory gap need be tried. The exact constant is

    C_s = (1/φ(sM)) Σ_{u unit mod sM} Σ_slopes M [1/g(A,u,n/e)−1/d(A)].

Indeed each u combines independently by CRT with q−1 nonzero classes modulo q, and each exceptional slope changes exactly one of them. The original random-period existence proof still works: a chamber pattern uses at most 77 slot addresses, and at least sq/(77²+1) disjoint translations of it are available. Its probability of occurrence at any one translate has the same strictly positive lower bound independent of q. A union bound over at most sqM unit classes proves simultaneous attainment by a single period when q is large enough. Taking the run length to infinity at fixed period uses the same prime number theorem in progressions as in the prime-period law.

If instead every prime factor of a large period Q exceeds M, then each nonzero raw difference o−o′ and b_o−b_o′ is a unit mod Q. So the reduced slope relation alone describes the whole lock, and distinct rational slopes cannot coincide modulo Q once Q>2M². The CRT base A and the φ(Q) units are independent. The same chamber-translate argument gives the exact formula κ+C₁/φ(Q).

## Reproduce the table

In the linked prime-period replay, replace `calc(W)` by `calc(W,s)`, and wrap its slope loop in `for(let u=a;u<s*M;u+=M) if(gcd(u,s)===1)`. Replace the grouping key by:
```js
const group=U.map((o,i)=>(e*b[i]-n*o)+':'+((((u*o-b[i])/M)%s+s)%s));
```
Use φ(sM) in place of 2880 for the normalization. The checked positive-term counts and floor sums at scaling 10^15 are:

| Word count | s | Term count | Floor sum |
|---:|---:|---:|---:|
|108|1|928|4668193704640916482|
|108|3|610|3359280343240656186|
|2|1|6270|25773037387085871960|
|2|3|4132|17174551206480755562|

The floor error is strictly less than the term count before dividing by φ(sM)·10^15. That enclosure certifies the direction of the small two-letter improvement. This does not claim that cofactor 3 is optimal among all smooth cofactors.
