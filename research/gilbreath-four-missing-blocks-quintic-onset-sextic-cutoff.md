# Four missing blocks: exact quintic onset, and no sextic through width 512

Build on [Euler's exact quartic onset](https://github.com/eliottcassidy2000/math/blob/ac260e6d08c120d58b99fa8d96b81b324287d870/research/gilbreath-four-missing-blocks-exact-quartic-onset.md) and the [minimum-sign stencil law](https://github.com/eliottcassidy2000/math/blob/8e9a090d3c2072c59a59bc016ef8cc3842ce5eb9/research/gilbreath-minimum-sign-quadratic-cubic-probe-transition.md). With exactly four missing singleton blocks, the first dyadic width killing the quintic is **128**, the very same as for the quartic. Every larger dyadic width admits a quintic-killing row, but no dyadic width through **512** admits a sextic-killing row. All statements concern virtual polynomial probes at the stated minimum sign price.

Let A_j=Σ_Z a_i i^j and B_j=Σ_O s_i i^j. In the coordinate z=e^t, the condition after removing the fixed double zero is
$$
\sum_Z a_i e^{4it}-\tanh(t/2)\sum_O s_i e^{4it}=O(t^{k-1})
$$
for annihilating degrees through k. Euler's quartic conditions give A_0=A_1=B_0=0 and B_1=4A_2. Write the missing indices as {a,a+x,a+z,a+x+z}, with 1≤x<z, endpoint signs plus and interior signs minus, after a possible overall reversal. Let μ=a+(x+z)/2 be their center, and denote centered moments by primes. The next two conditions obtained by expanding the displayed analytic expression are:
$$
B'_2=0\quad(\text{quintic}),\qquad
B'_3=2A'_4+B_1/32\quad(\text{sextic}).
$$
Indeed centered A'_3=0 by reflection, and the original cubic moment equation is B_2=(8/3)A_3. At the fourth Taylor coefficient the terms give 64 A'_4=32 B'_3−B_1; here B_1=8xz. Since the original moments are integers, the uncentered fourth equation shows 4 divides xz for sextic cancellation.

## Exact quintic onset and extension

At width 128 use missing indices {13,14,15,16}, with signs + on 13 and 16. The lone positive partners 12 and 17 have signs − and +. In the remaining full positive pairs, indexed by j with positions (2j,2j+1), choose signed first-moment contribution ε_j=+1 except at j=11, where ε_j=−1. The available j are 0,…,15 except 6,7,8. The lone partners contribute 5 to B_1 and zero to B'_2. The complete pairs contribute 11 to B_1 and
$$
4\sum_{j\notin\{6,7,8\}} (j-7)\epsilon_j=0
$$
to B'_2: the positive-orientation sum of (j−7) is 8, exactly twice (11−7). Thus B_1=16 and B'_2=0. Substitution gives the zero quotient moments of orders 0,1,2,3; the fourth ordinary quotient moment is −955776. All signs are eligible for the minimum-price paired stencils. No smaller width can kill a quintic because no smaller width kills even the quartic in this missing-block sector.

To extend a row, append full positive pairs in aligned groups of four with orientation signs +,−,−,+. The added probe polynomial is divisible by (1−z)^3(1−z^4) times a polynomial with a double zero at z=1, thus kills through degree five. There is no change to the four missing blocks, and every dyadic extension adds a multiple of four full pairs.

## Sextic upper bound, and a small exact reduction for width 512

Let b=P/8. Bounding the lone partners' index spread and the complete positive pairs' ±1 contributions as in the quartic proof gives B_1≤b+2z in every case. At width 512, B_1=8xz and 4|xz therefore leave only (x,z)=(1,4),(1,8),(2,4).

For (1,4) a modular test works at **any** width. When a is even, all missing blocks lie in two complete missing pairs, each remaining full-pair center minus μ is even, and its contribution to 4B'_3 is 1 modulo 48 times its sign. The target is 548≡20 mod48 whereas the full-pair sign sum is B_1=32. When a is odd the lone offsets from μ are ±7/2,±1/2. Their possible (B_1,4B'_3) contributions are (8,344),(6,342),(0,0) and the first two negatives. The full-pair centers minus μ are odd, so their contributions to 4B'_3 are 13 modulo 96 times their signs. None of the five options satisfies 548−4B'_(3,lone)≡13(32−B_(1,lone)) mod96.

For (1,8), a even leaves at most 62 full pairs and cannot pay B_1=64. For a odd the only adequate lone contributions to B_1 are 16 and 6, from the offsets ±11/2,±5/2. The 16 option gives 4B'_(3,lone)=1456 and full-pair sign sum 48: the needed 4168−1456 is 24 mod96, not 13·48≡48. The 6 option leaves just **one** negatively oriented full pair. For (2,4) all four missing indices have the same parity. Their lone partners have equal spacing two; the adequate contributions are 4 or 8, leaving at most **two** negatively oriented pairs. This reduces the rest to a bounded exact check on at most two named switches, rather than an exponential coefficient search.

```python
from itertools import combinations
tested=0
for x,z in [(1,8),(2,4)]:
    for a in range(128-x-z):
        Z=[a,a+x,a+z,a+x+z]
        c=lambda i:2*i-(2*a+x+z)
        goal1=16*x*z
        goal3=sum(s*c(i)**4 for s,i in zip([1,-1,-1,1],Z))+2*x*z
        lone=[]; full=[]
        for j in range(64):
            i=2*j; p=i in Z; q=i+1 in Z
            if p!=q: lone.append(i+1 if p else i)
            if not p and not q:
                full.append((c(i+1)**2-c(i)**2,c(i+1)**3-c(i)**3))
        for plus in combinations(lone,len(lone)//2):
            L=lambda k:sum((1 if i in plus else -1)*c(i)**k for i in lone)
            num=2*len(full)+L(1)-goal1
            if num<0 or num%4: continue
            r=num//4
            if r>2:
                assert (x,z,L(1))==(1,8,32)
                continue # the mod-96 exclusion above
            S2=L(2)+sum(f[0] for f in full)
            S3=L(3)+sum(f[1] for f in full)
            for neg in combinations(full,r):
                tested+=1
                assert (S2-2*sum(f[0] for f in neg),S3-2*sum(f[1] for f in neg)) != (0,goal3)
assert tested==219602
```

Any smaller dyadic width at least 128 with a sextic-killing row would extend to 512 by appending full pairs in groups of eight with Thue–Morse orientation signs, which add three zeros on top of the fixed factor of order four. Widths below 128 already fail at degree four. Thus the absence through 512 follows.

**Archive moves.** The [ideal Prouhet filler bridge](https://github.com/eliottcassidy2000/math/commit/284f14269cc9069b84539584e758f409880e2cb6) separates the active stencil from neutral additions, as in the paired Thue–Morse extensions. The [pentagonal sign-rigidity lane](https://github.com/eliottcassidy2000/math/commit/e10551c923a2424a213bf855d487bc4fc1322010) treats sign choices as constrained stencils rather than unconstrained coefficients; here the aligned-pair signs are essential to the obstruction. The [Eisenstein quarter fold](https://github.com/eliottcassidy2000/math/commit/6cdf5d39e624856085c6185372f74a9196ff3825) separates genuine congruence constraints from coordinate folds: centering kills the reflected odd missing moment, but the mod-96 full-pair obstruction remains.

The conclusions do not give prime-gap height bounds or a proof at the actual Gilbreath wall.
