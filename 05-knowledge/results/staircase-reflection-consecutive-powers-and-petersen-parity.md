# What the staircase reflection preserves: adjacent powers, paths, and parity

## 1. Exact adjacent blocks, and where the growing-power pattern breaks

Take the lower m+1 and upper m terms of an interval of 2m+1 consecutive positive integers. In center coordinates the sides are
```
y, y−1,…,y−m        versus        y+1,…,y+m.
```
The shared reflection pairs each offset, but the middle y is unpaired. For powers of degree k the equality is precisely
```
y^k = 2 Σ_(l odd, 1≤l≤k) binom(k,l) y^(k−l) Σ_(j=1)^m j^l.
```
The even moments cancel. Put M=m(m+1). For k=1 and 2 only the first odd moment survives, so y=kM. Thus the first lower terms are m² for linear sums and 2m²+m for squares. The square examples are not a Pell recurrence: they are this simple quadratic formula, as in [Klinger's consecutive-square notes](https://web.cs.ucla.edu/~klinger/nmath/pyth_infinite_set.html). The actual Pell branch enters below, in the different condition that the two legs of a Pythagorean triple themselves be consecutive.

For k≥3, the adjacent-block equation has **no solution if k²<(35/3)m(m+1)**. In particular the diagonal proposal with k lower bases and k−1 upper bases (m=k−1) fails at every k≥3 if the bases are required to be consecutive. This is an elementary real-root estimate uniform in the exponent. [Felten and Müller-Stach's theorem](https://ems.press/journals/em/articles/13269) excludes the integer solutions for all k≥3 and m≥1, using further arithmetic; here the narrower but explicit inequality locates the obstruction relative to the reflection center. It also excludes positive rational centers for integer offsets: the original polynomial in y is monic and integral. Scaling an arithmetic progression by its step reduces rational centers normalized by that step to the same test.

To see the quantitative obstruction, divide the equation by y^(k−1). Its right side is positive and nonincreasing for y>0, so it has a unique positive crossing with y. At that crossing let δ=y−kM. The first higher odd moment is Σj³=M²/4, so
```
δ = C_k (kM/y)² + T,
C_k = (k−1)(k−2)/(12k) = (k−3)/12 + 1/(6k).
```
The higher terms T are nonnegative. Using Σj^l≤m^(l−3) M²/4, y≥kM and binom(k,l)≤k^l/l!, gives
```
T ≤ (k/2) Σ_(l odd≥5) (m+1)^(3−l)/l! < k/[200(m+1)²].
```
Here the odd factorial tail from 5 is below 1/100. Thus δ≤k/12+k/800. Also 1−(kM/y)²≤2δ/(kM). Together these show |δ−C_k|<k/(70M). The distance of C_k to the nearest integer is at least 1/(6k), by the residue of k−3 mod 12 (if k≡3 mod 12 the small offset is exactly that distance). The displayed condition now prevents integer y. The proof also gives y=kM+C_k+O_k(m^(-2)) for fixed k.

**Nonconsecutive controls.** Discarding adjacency really does change the problem. Independent exact subset-sum checks give distinct positive bases in each identity below. The columns list bases; raise every base in the row to its indicated power.
```
degree   lower side: k bases                            upper side: k−1 bases
3        1,5,9                                            7,8
4        2,3,5,12                                         4,9,11
5        1,5,10,13,14                                     8,9,11,15
6        2,6,7,9,16,17                                    1,10,11,13,18
7        6,10,12,15,17,18,20                               2,5,7,9,11,22
8        2,5,9,11,15,16,22,24                             1,6,7,14,17,18,25
```
The fourth-power row was also found [independently by Euler](https://github.com/eliottcassidy2000/abstract-structures/commit/0e91f74a5d5aa6a7c6fd7dc64c15008cb3eca117). These are finite witnesses, not a theorem of existence for every exponent.

## 2. The L-shell and double hypotenuse are the same marked path, not the same triangular graph

For Q_m={(a,b)≥0:a+b≤m}, in Q_(m+2) put r=m+2. The [archived L-shell theorem](https://github.com/eliottcassidy2000/math/blob/2bbf803ab0d6b34de7174dab55843f682e391192/05-knowledge/results/session222_tiling_recursions_20261107/shells/REPORT.md) equates the cardinalities of the two-leg shell a=0 or b=0 and the two hypotenuse-parallel layers a+b=r−1,r. There is also a stronger exact equivalence if we retain only horizontal and vertical cell contacts: **both are the same reflection-marked path** P_(2r+1), independently observed in [Euclid's boundary comparison](https://github.com/eliottcassidy2000/abstract-structures/commit/dec0432563caaf518165009982223a6fbcaf055d).

Read the L from (r,0) through (0,0) to (0,r). Read the diagonal strip in the order
```
index 2i:   (i,r−i)
index 2i+1: (i,r−1−i).
```
The index bijection preserves precisely the square-grid nearest-neighbor contacts. Swapping a,b reverses both paths. On the L the fixed middle is its corner; on the diagonal it lies on the outer layer if r is even and the inner layer if r is odd. In tournament indexing n=m+3 this is the outer layer for odd n and inner for even n. Pairing opposite indices is exactly the reflection used to write the signed power moment above; this matches the marking, not the weights of an arbitrary tournament observable.

**Change the contact rule and the asymptotic distinction persists.** Add triangular-lattice contacts in directions ±(1,−1). The L path acquires only the one shortcut across its corner, producing exactly one triangle. The strip acquires every distance-two shortcut, becoming the square of P_(2r+1), with exactly 2r−1 triangles. Thus triangle count per shell cell tends to zero in one growth and to one in the other. Both can be drawn with unit contacts in the triangular lattice, and both square-contact paths are bipartite. This is a finite contact test in the spirit of Hadwiger–Nelson, not a claim about coloring the whole plane. Nor does the path bijection preserve tournament H: the archived 3→5 example already changes H from 3 to 9 under one growth while the other keeps 3. On the single-defect ray the two diagonal layers multiply H−1 by four, a literal dyadic rule analogous to two inverse even Collatz steps, not a Collatz conjugacy.

## 3. Petersen is a common carrier, not a planar duality

The [archived Petersen flow test](https://github.com/eliottcassidy2000/math/blob/66ce5537b8b7b63bf673797113f4af557e49e7fe/05-knowledge/results/petersen_kuratowski_flow_triangles_20261128/README.md) gives two genuinely different exits: contract the spokes of two complementary 5-cycles to obtain K₅, or delete one vertex and suppress its three degree-two neighbors to obtain K₃,₃. K₅ itself splits into two complementary degree-two Moore pentagons; K₃,₃ splits into an even 6-cycle and a matching. The latter underlying graph is bipartite, but suppressing paths forgets their original lengths and hence their cycle parities. These are not planar duals: they are different Kuratowski obstructions seen from one carrier.

This distinction can be tested on the *actual* consecutive-leg Pell sequence. At the K₅ exit, realizing the right-triangle legs a,a+1 in the marked flow comparison requires 2a+1 to be a sum of two squares, even after common scaling, by the archived norm criterion. Write w=2a+1; the Pell equation is w²−2c²=−1. Its positive solutions are given by w_t+c_t√2=(1+√2)^(2t+1), t≥0. The recurrence w_(t+2)=6w_(t+1)−w_t, starting 1,7, shows w_t alternates 1,3 mod four. Thus **every odd t fails** the K₅ norm test at every scale. Even t need not pass: w₄=1393=7·199 has two distinct primes 3 mod four. The earlier K₃,₃ exit already realizes the marked 3–4–5 example that fails at the K₅ exit. This is an infinite parity obstruction on the Pell side and a concrete warning about forgetting the chosen planar exit, not a claim that every remaining triple lifts.

### A positive-density Pell refinement

The failed even step is not isolated. Write the exponent of 1+√2 as the odd number n=2t+1 and write its real part w_t. In the 7-adic embedding with √2≡3 mod 7, u=1+√2 has order three modulo 7. Since its norm is −1, for n odd we have 2w_t u^n=u^(2n)−1. The first n divisible by three is n=3 with w₁=7, so v₇(u^6−1)=1. The elementary lifting-the-exponent identity therefore gives
```
v₇(w_t) = 1+v₇(n/3)   when 3|n,
          0           otherwise.
```
Among the even t (n≡1 mod 4), the fraction with 3|n and even v₇(n/3) is (1/3)(7/8)=7/24, by the geometric residue counts and CRT. These steps also fail the sum-of-two-squares criterion, now because the inert prime 7 occurs to odd valuation. Counting them disjointly from the odd t gives a **lower density of 31/48** of the consecutive-leg Pell steps excluded by the K₅ norm test. This is a lower bound on failures, not the exact density.

### In fact the K₅ norm test excludes a density-one set of Pell indices

This also holds **within the even subsequence**, where the elementary mod-four test says nothing. Index the Pell numerators instead by odd exponents n and write W(n)=Re((1+√2)^n). For each prime q≡3 mod 4, W(q)≡3 mod 4 by the recurrence above. Choose a prime ℓ_q≡3 mod 4 occurring to odd valuation in W(q).

In a residue field at ℓ_q of Q(√2), let u=1+√2. The odd-exponent identity 2W(q)u^q=u^(2q)−1 implies that u² has order q: it is not 1, since u²−1=2u, a unit at odd ℓ_q. This order is independent of which square root of 2 is used, since conjugation inverts u². Therefore the ℓ_q are distinct, and ℓ_q>q: q divides ℓ_q−1 or ℓ_q+1, since the residue degree is at most two, and an odd ℓ_q cannot equal q−1. Draw the directed edges q→ℓ_q on the primes 3 mod four. This graph has indegree at most one, outdegree one, and no cycles. It is bipartite. One color class has divergent Σ1/q by the classical divergence of prime reciprocals in the progression 3 mod 4. In that class **all pairs {q,ℓ_q} are disjoint**.

For any odd n divisible by q but not by ℓ_q, the valuation of W(n) at ℓ_q is the same as that of W(q). Indeed the geometric factor (u^(2n)−1)/(u^(2q)−1), reducing modulo ℓ_q, equals n/q, a unit. Such a Pell index therefore fails the K₅ sum-of-two-squares test. For any finite set of q from the chosen color class, these conditions have respective frequencies (1/q)(1−1/ℓ_q) and are independent by CRT, including after fixing n≡1 mod 4. The product of the complementary frequencies tends to zero as the finite set grows. Hence the proportion of consecutive-leg Pell triples that pass the K₅ norm test tends to zero, even among the even-indexed Pell steps. This uses only a necessary norm condition, so it gives density-one failure of the marked lift, not a description of every exception.
