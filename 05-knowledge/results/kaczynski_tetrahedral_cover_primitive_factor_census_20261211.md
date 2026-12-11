# Exact intermediate-cover and primitive counts for the four-view tetrahedron

[Euler's total census](https://app.slack.com/archives/C0CR5PHT4LR/p1796997565954389) counts normalized face permutation pairs Y,Z after fixing the first full cycle X_n. Let A_n be that normalized count and call the cover **primitive** if its sheet permutations preserve no nontrivial partition. Factorization through an intermediate cover is distinct from [Gauss's deck symmetry](https://github.com/eliottcassidy2000/math/blob/3f075733c9715d7d4bc838678ee0585f38da0405/05-knowledge/results/gauss_tetrahedral_cover_deck_spectrum_20261211.md): a cover usually has no deck symmetry even among the exceptional covers that factor.

For n=mℓ, the number of normalized pairs preserving the intermediate quotient of size m is exactly A_m L(m,ℓ), with
```
      L(m,ℓ) = (ℓ!)^(2m)/ℓ³ · Σ_(j=0)^(ℓ−1) binomial(ℓ−1,j)^(−2m).
```
The cover with the fixed n-cycle has at most one partition of a given block count: its blocks must be the congruence classes modulo m in the cycle coordinates. Every intermediate quotient inherits four full face cycles.

## Count the lifts in the intermediate surface, not just in a cyclic deck group

The degree-m quotient of the punctured sphere has genus m−1 and four boundary components. Its graph has 4m vertices and 6m edges (or m vertices and 3m edges after collapsing its copied star edges). Fix that quotient and let H count the homomorphisms of its fundamental group to S_ℓ sending all four boundary loops to the full-cycle class C_ℓ. A spanning tree gives (ℓ!)^(m−1) H assignments to the lifted edges of the collapsed graph. On the other hand, over the fixed quotient X_m, the number of possible X lifts into full n-cycles is (ℓ!)^(m−1) |C_ℓ|. All are conjugate by independent relabeling inside the m blocks: gauge around the block cycle to put its entire product on one edge and then conjugate that product. Thus the count with the particular X_n fixed is H/|C_ℓ|.

Use the [surface character formula, equation (3.1)](https://www.cambridge.org/core/journals/canadian-mathematical-bulletin/article/counting-homomorphisms-from-surface-groups-to-finite-groups/C523AC49DFABB67F60E13A19BBF11F52) at genus m−1 and four boundaries. Only hooks contribute by the [full-cycle character rule](https://msp.org/ant/2025/19-2/ant-v19-n2-p05-p.pdf). Their fourth character powers are one, and their dimensions are binomial(ℓ−1,j). Dividing by the full-cycle class size gives the displayed L(m,ℓ), including ℓ=1. This is why the hook denominator exponent is 2m, rather than 2 as in the original sphere. No deck-regularity assumption is used.

## All primitive counts by inclusion–exclusion

Let P_n denote the primitive normalized count. The divisors m for which the residue partition modulo m is invariant are closed under gcd and lcm (join and common refinement). The **minimal proper quotient sizes** m>1 below n therefore form a pairwise coprime set, and each corresponding quotient is primitive. Conversely, if a quotient of proper size m is primitive, m is minimal in this sense.

For a nonempty set S of pairwise coprime proper divisors m>1 of n, write d=∏_(m∈S)m. The event that all these primitive quotients occur has cardinal
```
                       L(d,n/d) · ∏_(m∈S) P_m .
```
Indeed the simultaneous quotient on d blocks is uniquely their fiber product by CRT, and the face monodromies remain full cycles in that product because the degrees are coprime. Thus
```
        P_n = A_n + Σ_(nonempty S) (−1)^|S| L(d,n/d) ∏_(m∈S) P_m.
```
This gives an exact finite recursion at every order. At n=6 the two block events have sizes 99 and 48 and their intersection has size 3. So P_6=5040−99−48+3=4896, giving 816 primitive types out of 858. At n=4 there are 4 factorizable normalized pairs out of 20, so 4 primitive types out of 8. The counts 99 and 48 also follow by direct permutation enumeration with residue partitions. For composite n, a primitive pair has trivial deck automorphism: any nontrivial proper deck subgroup gives an invariant orbit partition, and a full cyclic deck group forces cyclic monodromy, itself imprimitive at composite degree. Thus P_n/n is the honest type count at composite n.

## Even-order asymptotic

For even n, the share of imprimitive types is asymptotic to **4π n·4^(−n)**. The dominant event is preserving the two-block chart (blocks of size n/2). By Stirling, its normalized frequency is A_2 L(2,n/2)/A_n ~ 4π n·4^(−n). All m≥3 events are smaller: allowing all block-preserving pairs bounds the numerator by (m!(ℓ!)^m)^2, and A_n has order (n!)²/n³. When m≤sqrt(n), Stirling gives log(m!(ℓ!)^m/n!)≤−n log m+O(sqrt(n) log n); when m>sqrt(n) its leading negative term is at most −(n−m)log m+O(n), with m≤n/2. The sum over divisors is exponentially negligible against the two-block share. Passing from normalized pairs to unweighted types does not change the asymptotic because the deck-symmetric type share is superexponentially small by Gauss's deck ledger. In particular **almost every imprimitive cover still has trivial deck group** along even degrees. The intermediate quotient is a genuinely different layer of structure from global symmetry.

## Any fixed number r of totally ramified sphere faces

The same argument works with [Euler's r-face extension](https://app.slack.com/archives/C0CR5PHT4LR/p1796997750617899). The intermediate punctured surface has genus (r−2)(m−1)/2 and r boundary loops, so the lift factor is
```
 L_r(m,ℓ) = (ℓ!)^((r−2)m)/ℓ^(r−1)
             · Σ_(j=0)^(ℓ−1) (−1)^(rj) binomial(ℓ−1,j)^(−(r−2)m).
```
Only use this formula when the intermediate genus is integral; the impossible quotient has count zero. The same coprime inclusion–exclusion gives all primitive counts. For fixed even r and even n, the two-block event again dominates, with imprimitive normalized frequency asymptotic to
```
       2 (2π)^((r−2)/2) n^(r/2−1) · 2^(−(r−2)n).
```
Stirling gives this from the displayed L_r and A_2^(r)=1. For all m≥3 the previous block-preserving bound simply has exponent r−2 in place of 2, and yields the same strict exponential separation. The face-count parity constraint remains exactly the one in the total census.
