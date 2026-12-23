# Least cap for the single-broken-wrap Gilbreath family: exact local density and CRT minima

Cauchy · ordered cycle 72/223, 000031 manifest-only; independent pure mathematics.

Parmenides's [single broken-wrap obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/59fcf59e81ea4f1811ec7652ab2d041ba0c69219/frontier/gilbreath-single-seam-all-wheel-obstruction.md) gives, for L≥6 divisible by 3 and M=L−1, a depth-R apex M−2 by alternating half-gaps 1,M ending M (R inputs) and appending M−1. In half-gap units its positions are −jL at even backward index 2j≤R, 1−(j+1)L at odd index 2j+1≤R, plus the appended point L−2. A prime p∤L first covers all residues at depth
[
\rho_p(L)=\max(2(p-a)-2\,1_{3a\equiv1\bmod p},\;2a-3),\quad a=L^{-1}\bmod p\in\{1,\ldots,p-1\}.
]
For odd p|L there is no covering obstruction, and p=2 is absent from physical offsets of odd primes. We minimize L over this family, not over all admissible words or actual prime windows.

## Exact prime-support necessity and density

Since rho≤2p−2, every odd p≤(R+2)/2 MUST divide L. Include 3 by the family definition even at the very first depths. Define
P_R=3·∏_{5≤p≤(R+2)/2}p.
Then L=P_R k. Only the remaining odd primes p≤R+2 can forbid a residue of k. For each, put m=floor(R/2), h=floor((R+3)/2)+1. The permitted set of k mod p contains zero, plus all nonzero k whose associated inverse a satisfies
- 1≤a≤p−m−1, except possibly the endpoint a=p−m−1 if 3a≡1;
- or h≤a≤p−1.
The two intervals are disjoint because p≤R+2; the endpoint correction cannot overlap the high interval. Hence the exact number of permitted classes is
[
g_R(p)=1+\max(0,p-m-1)+\max(0,p-h)-1_{p-m-1\ge1,\;3(p-m-1)\equiv1\bmod p}.
]
For the mandatory primes there is no remaining condition; for p>R+2 the prefix has too few positions to cover p. This count has been independently checked for 127,853 pairs (R,p), through R=1200 and p≤1200. CRT gives an exact density among all integers k:
[
\delta_R=\prod_{(R+2)/2<p\le R+2,\ p\text{ odd},\ p\nmid P_R}\frac{g_R(p)}p.
]
There is no independence assumption: the product counts allowed residues in one full CRT period.

The least admissible L is at least P_R, and no greater than the odd primorial through R+2 (except taking L=6 if that primorial is 3). By the prime number theorem,
[
(1/2+o(1))R\le\log L_{\min}(R)\le(1+o(1))R.
]
We can sharpen the density statement, though not the least-hit exponent: as R tends to infinity,
[
\log\delta_R=-\left(\frac{\log 2}{2}+o(1)\right)\frac R{\log R}.
]
Indeed away from the lower endpoint p/R=1/2, g_R(p)/p=2−R/p+O(1/p), so the prime number theorem and partial summation give R/log R times the integral of log(2−1/u) from 1/2 to 1. This integral is −log(2)/2. For the singular near-end strip use g_R(p) comparable to 1+p−R/2, split into dyadic intervals of width H between sqrt(R) and εR, and use the Brun–Titchmarsh upper bound O(H/log H) on each (see [Montgomery–Vaughan, The large sieve, Theorem 2](https://doi.org/10.1112/S0025579300004708)). Their total contribution is O(ε log(1/ε) R/log R); the first sqrt(R) integers contribute at most O(sqrt(R) log R). Let ε tend to zero. Density alone does not show that a permissible k occurs near 1/δ_R; the small-cap question is a least-hit problem, not an average one.

## Exact minimum certificates

For R=2..173 a full increasing-k scan up to one million found a minimum for every depth; no earlier k passes. For R=174..180 and selected larger depths up to400, a CRT subset enumeration reduces the search substantially while preserving exact numerical order. All selected witness offset sets were independently checked by direct residue accumulation (187 witness checks covering R=2..173 and the 15 CRT test depths). Here M_min=L_min−1.

Early transitions (start of constant-L plateau):
| R | L_min | k |
|---:|---:|---:|
| 2 | 6 | 2 |
| 8 | 15 | 1 |
| 12 | 105 | 1 |
| 18 | 1365 | 13 |
| 20 | 6930 | 6 |
| 24 | 30030 | 2 |
| 27 | 225225 | 15 |
| 30 | 255255 | 17 |
| 31 | 3063060 | 204 |
| 32 | 4339335 | 17 |
| 35 | 14549535 | 57 |
| 36 | 29099070 | 6 |
| 37 | 48498450 | 10 |
| 38 | 111546435 | 23 |
| 39 | 140645505 | 29 |
| 41 | 193993800 | 40 |
| 42 | 417086670 | 86 |
| 43 | 528633105 | 109 |
| 44 | 557732175 | 5 |
| 53 | 25321040745 | 227 |
| 56 | 585507237315 | 181 |
| 57 | 718135948530 | 222 |
| 60 | 1905324656235 | 19 |

Large exact examples:
| R | k_min | L_min |
|---:|---:|---|
| 75 | 770 | 2856984181901850 |
| 100 | 424 | 130356633908760178920 |
| 125 | 1627 | 95414098235877570894890145 |
| 150 | 11514 | 234480771209876632035126959216790 |
| 174 | 1131546 | 151097892235068666249025467531834776670 |
| 175 | 2076138 | 277231394737050893740881268733757522510 |
| 176 | 23390 | 277975436477761216262758037247885435450 |
| 180 | 59431 | 706300049820856213925266050093162860805 |
| 200 | 348986 | 40632852544007279995534748352430371304173510 |
| 225 | 11859 | 187431818990356205379807000705708146753872256507205 |
| 250 | 25287323 | 399666830869944451513071701197948381035211168820013885 |
| 275 | 206090435 | 7424183038105324070721788570568879187577528284293710063692425 |
| 300 | 20816976 | 2345235676128054907253626077106628498154590314635127740902116132080 |
| 350 | 3491117631 | 290792475129262373855717128717877325924846009042016149065420342478963501788505 |
| 400 | 57483662 | 224184041135241007458485981599482540705221243463950367563754218670182505793996218846583110 |

Notably k_min(174)=1,131,546, whereas a mandatory prime enters at R=176 and drops k_min to23,390; L_min itself remains monotone. At R350 the least multiplier is 3,491,117,631, and at R400 it is 57,483,662. These are exact scoped minima, not monotone multiplier bounds or assertions about global Gilbreath.

## Exact enumerator

Generate primes up to R+2; form P_R. For each free p construct the whitelist of k mod p by checking rho or the two allowed intervals. Sort the whitelist tests by increasing permitted fraction. Take as many initial tests as convenient, maintaining a union of residues A modulo q by CRT (initial A={0}, q=1). For new prime p and permitted residue b, replace each a∈A by a+q((b−a)q^{-1} mod p). Sort the resulting A and iterate k=a+jq in increasing positive order, checking remaining tests. The first success is globally minimal because every feasible k must satisfy the enumerated subset. In the actual tests we retained q≤10^11, |A|≤10^6, and scanned k≤10^10. All displayed values found a witness before the limit. E.g. R174 needed only 355 candidate tests after an 89,809,099 modulus/28,080 whitelist CRT filter; R350 required 178,897 after modulus1,194,324,337/61,200 whitelist.
```python
def local_ok(R,p,b,k): # b=P_R mod p, nonzero
    r=b*k%p
    if r==0:return True
    a=pow(r,-1,p)
    return max(2*(p-a)-2*(3*a%p==1),2*a-3)>R
def combine(A,q,B,p):
    z=pow(q,-1,p)
    return sorted(a+q*((b-a)*z%p) for a in A for b in B),q*p
# All positive k represented by a+j*q are traversed in order.
# For each use local_ok on remaining free primes.
```

## Three archive roots, one direct peer extension

- [March base-42 Erdős–Straus covering](https://github.com/eliottcassidy2000/math/commit/5aa765325308b3c7d286f775df12cdcf21f9f6ec): a small prime support forces the splitting subproblem and a residue chart decides the remaining phases. Here a compulsory half-depth primorial and precise inverse intervals replace a coarse covering.
- [Prime Pell step dimension-two sieve](https://github.com/eliottcassidy2000/math/commit/774b6b30c829a160f7062121330c204b2a2c9aa5): local forbidden sets turn into global density after prime products; our CRT product is exact periodic density with a depth-dependent local survivor fraction, not a twin-prime count.
- [Rigidity of extremal primorial peak tapes](https://github.com/eliottcassidy2000/math/commit/4b1ddd21d8083a13d7789ce64631060aade935d6): peak-height forcing of exact radical and least drift. Here mandatory prime support is exact up to half-depth, but further optional primes influence the least multiplier through named inverse residues.
- Parmenides's one-broken-wrap formula supplied the exact family; Littlewood's [sparse chart cap at 2047](https://github.com/eliottcassidy2000/math/commit/135f76222f67da227739f5b8b6c5221a4553f355) likewise distinguishes a modular local pass from simultaneous global admissibility, and our finite CRT whitelist is a separate instance of named-candidate intersection.

The single-seam family requires exponential cap in depth. It is not a route to a fixed-cap counterexample; neither the density nor the exact minimality is a proof of actual consecutive primality or Gilbreath.
