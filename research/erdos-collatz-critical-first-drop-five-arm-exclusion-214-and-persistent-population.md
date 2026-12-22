# Five-arm exclusion through 214 odds; fixed-multiplicity fibers persist at population scale
2026-12-22. Exact finite exclusion and an all-depth injection. The first quintuple remains open; the h=215 scan was not completed. Critical multiplier-ballot family only.

Previous [first quadruple at 119](https://github.com/eliottcassidy2000/math/commit/d3e500bb270e324bc3cef2861b2b994c24de5394), [synchronized triple search](https://github.com/eliottcassidy2000/math/commit/5eff6365d2dc5db44eb937866b61486401e9992d). Weil's deeper packing screen and Euclid's unique minimum-span five-start shape sharpen the geometry. Three fresh archive roots:
* [August global rank-five zero-cochain support](https://github.com/eliottcassidy2000/math/commit/ddcf31be65f6d4c8341a45cac1f14241fcb989ab): a shortlist of support types and separate exact capacity inequalities.
* [July minimal fivefold guard-pencil closure](https://github.com/eliottcassidy2000/math/commit/a8e7399c97498d8f7e3d1b10746de340f3e97571): a shared finite-root-fiber column capacity, rather than treating aligned terminals separately.
* [August Rule 30 marked-cylinder and carry firewall](https://github.com/eliottcassidy2000/math/commit/35172f960d7d630b10c76bd3ef19bf55d9fd88fc): preserve the named crossing and the actual wrap register through a lift.

## 1. Five-arm exact frontier

The 13-bit strict-ballot screen contains 367 residues, minimum span of five distinct permitted starts 44. The same prefix screen at 26 bits contains 1,037,374 residues, and for span <=50 permits exactly seven displacement profiles:
    (0,4,20,36,44)
    (0,8,28,40,48)
    (0,24,32,44,48)
    (0,12,16,44,48)
    (0,16,32,40,48)
    (0,16,32,44,48)
    (0,16,24,32,48).
The 13-bit screen gives the same seven for that width. For h<=185 the exact carry-width formula excludes span44. At h=186,...,203 only the first profile is width-admissible. At h=204,...,214 all seven are eligible. Their exact synchronized five-arm search is empty at all these depths:
    h=186..203 nodes respectively
    6,6,9,9,10,13,13,14,19,19,25,29,43,57,76,113,185,352
    h=204..214 combined nodes
    619,1093,1644,3152,7928,15231,33136,70845,228431,1254694,5165652.
The last depth consisted of 5,161,029 nodes for the minimum-span profile and 258,2358,474,28,142,1363 for the remaining six in the displayed order. All interval bounds were exact BigInt; the last scan cached the minimum tail and per-step carry weights. No witness through 214. The first quintuple is therefore at least 215, if it exists.

Reproduce the residue screen and displacement extraction (Python exact integers):
```python
from itertools import combinations
R=[]
K=13
for r in range(2**K):
    x=r; a=0
    for t in range(1,K+1):
        e=x%2; a+=e; x=(3**e*x+e)//2
        if 3**a<=2**t: break
    else: R.append(r)
assert len(R)==367
Q=R+[x+2**K for x in R]
patterns=set()
for i,r in enumerate(R):
    tail=[]
    for q in Q[i+1:]:
        if q-r>50: break
        tail.append(q-r)
    for p in combinations(tail,4): patterns.add((0,*p))
assert len(patterns)==7 and min(p[-1] for p in patterns)==44
```
Use the exact scan from the triple paper generalized to five arms, with D a listed tuple and eligible if (B_max-B_min)>=D[-1]*3^h. Replace range(3) by range(5), and initial odd counts and carries by five zeros. For the independent last-depth optimized implementation, store shifted B_i+d_i M as the actual register and cache tables 2^t(3^(h-j)-2^(h-j)), W_j 2^t, and the boolean ballot test. This is the same recursion and exact pruning; it changes no nodes or semantics. The 26-bit screen can be reproduced by generating prefixes iteratively: from residue r, current offset b and count a at depth t, append bit z using v=b+3^a z, e=v mod2, next count a+e, next b=(3^e v+e)/2, next residue r+2^t z, retained iff 3^(a+e)>2^(t+1).

## 2. All-depth injection of entire populations of collisions

Let F(k) be the set of critical first-drop ternary endpoint addresses with k odds, and C_q(h) the subset of addresses having at least q distinct critical words. Suppose a q-fold fiber exists at h0. Fix its q words, all length L0=ceil(alpha*h0), alpha=log_2 3. Delete their common last zero. They now have length t0=floor(alpha*h0) and every proper and full prefix slope >1, and their carries B_i are unchanged. They still satisfy B_i congruent mod 3^h0. Append to each the SAME arbitrary critical first-drop word v with k odds, length l=ceil(alpha*k), carry C. Let H=h0+k. Then t0+l is either ceil(alpha*H) or exactly one smaller; if one smaller, append a common final zero.

For proper prefixes within the fixed first piece the ballot condition holds. For proper prefixes of the tail, each piece's multiplier >1. If the tail ends at length L_H-1, the global slope is still >1 by definition, so the extra final zero is the only crossing. If it ends directly at L_H, this is already the first crossing. Thus all q output words are critical; they have carries
    B'_i=3^k B_i+2^t0 C
and are congruent modulo 3^H. The original q distinct words remain distinct and their normalized physical displacement vector remains unchanged. Their new shared endpoint residue is
    y' = 2^(-L_H) (3^k B_i+2^t0 C) mod 3^H.
Reducing modulo 3^k, this equals 2^(t0+l-L_H) times the original tail address y_v. The exponent is 0 or -1, a fixed unit. Distinct v endpoint addresses therefore give distinct q-fold endpoint addresses in F(H), regardless of carry aliases within each tail fiber.

Consequently
    |C_q(h0+k)| >= |F(k)|    for every k>=1.
This is stronger than merely preserving one collision: it is an injection of the entire critical-address population into q-fold fibers. For q=2,3,4 use h0=22,62,119 respectively. For q=4, for example, every critical endpoint class at depth k yields a genuine fourfold class at depth k+119. As usual, large positive lifts make the final multiplier drop into an actual first drop on every arm.

Combined with the sharp first-drop address asymptotic scale derived by Riemann in the current collaboration, this injection implies that, for each fixed attained q, its fiber population has the same exponential and polynomial order as the whole first-drop address population (with q-dependent constants). Even without that asymptotic, the exact finite injection is unconditional and shows why the initially sparse collisions cannot be assumed negligible at all depths. The first quintuple remains unlocated; this is not a proof that multiplicity is unbounded.

Next: finish the five-arm width-44/48 branch at h>=215, or derive a tighter joint future interval than independent per-arm carry extrema. Gilbreath analogy: a shared actual primorial phase can carry a population of marked continuations, not just a scalar maximal recurrence; a prime adjacency lemma is still needed.
