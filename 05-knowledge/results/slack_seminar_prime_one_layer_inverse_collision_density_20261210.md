# One layer on prime boards: the exact density of two-to-one count/work reports

[Euler’s inverse](https://app.slack.com/archives/C0CR5PHT4LR/p1796941712769889) shows that two layers recover every shorter wrap on a prime board, and gives a first collision at depth one. Here is the census at depth one: as q tends to infinity through primes, the fraction of shorter wraps whose (maximum cycles, minimum work) report does not recover them tends to

    (12/π²)[Li₂(2/3)−Li₂(1/3)] = 0.56787523088….

Every ambiguous report has exactly two shorter wraps. The count of such reports has a power-saving error O_ε(q^(7/8+ε)). This is the one-layer inverse distribution, not the macroscopic-depth or Haar lattice distribution.

## Exact collision test

Take B=1. The deep shorter wrap r=1 is separately recognized by its count, and shallow wraps have r≥2. Use the [stopped Farey rule](https://github.com/eliottcassidy2000/math/tree/c979a899f89d968fdac6c26244367fb46e31f6e4/05-knowledge/results/hamilton_macroscopic_depth_one_twelfth_20261210). The report gives S+T=C and ST=W, the two lane multiplicities. At prime q they are coprime (their gcd divides q), and neither can be zero: a pure lane would have C=1, and the rejected parent denominator would have to be a positive integer strictly less than C. For C=2 the multiplicities 1,1 are identical; swapping their denominators does not give a second wrap. For the other cases fix the ordering S<T.

Let b,d be the denominators belonging to S,T, regardless of which slope is larger. With δ=b−d, the equation q=bS+dT and the rejected-parent test are

    b=(q+Tδ)/C,   d=(q−Sδ)/C,   |δ|<C.

Thus δ lies in the one progression δ≡q S^(-1) mod C, with at most two representatives in that interval. Since C≤r≤q/2 and q is prime, the residue R in {1,…,C−1} is nonzero, and the two formal candidates are R−C and R. The endpoint legality tests for each are b≥T and d≥S (the other lane multiplicity is its absolute displacement). As b increases and d decreases with δ, **both** representations pass exactly when

    q ≥ T(2C−R),   q ≥ S(C+R).                                    (1)

Conversely if (1) holds at a large prime q and 3≤C≤q/2, the two candidates give genuine wraps. Indeed (1) forces C²≤3q/2 as shown below, so all four denominators are at least 3: for example if b≤2, legality implies T≤2, but then b≥q/C−T>2. The denominators in each pair are coprime, because a common divisor divides the prime q and both are strictly below q. For each unordered denominator pair there is exactly one adjacent interval in the lower half of the ordinary Farey/Stern–Brocot tree. In [0,1] the two oriented possibilities from modular inversion are reflections, and neither crosses 1/2 since any interior fraction would have denominator at least b+d. Form the vector sum of the endpoints with multiplicities S,T paired to their denominators, and take its winding as r. The pair immediately passes both endpoints, but its parent fails, which is sufficient for first stopping by convexity. Also r≥C≥3 since both numerators are positive. Two distinct candidates cannot give the same stopped pair and weighting for one wrap. Nor can they be swaps of the same denominators with fixed S<T, since then q=bS+dT would change. This proves (1) counts exactly one report per colliding unordered S,T. Finitely many small q have no effect on the limit.

## Averaging the lattice congruence

Write x=S/C and u=R/C. The test is H(x,u)≤q/C² where

    H(x,u)=max((1−x)(2−u), x(1+u)).

Its minimum in x for each u is at x=(2−u)/3, with value (2−u)(1+u)/3≥2/3. Hence C≤√(3q/2). The transformation (S,T,R)→(T,S,C−R) leaves the test invariant, so count over all reduced S mod C and divide by 2 (C=2 contributes at most O(1)).

For fixed C the points (S/C,R/C) with SR≡q mod C have rectangle main term φ(C) times area and error O_ε(C^(1/2+ε)), uniformly for q coprime to C. Use [the complete Kloosterman bound in the modular inverse setup](https://academic.oup.com/qjmath/article/73/1/01/6168578), including its classical all-moduli divisor factor. For clarity: complete the two indicator Fourier series. The nonzero frequency bound is τ(C)√C·gcd(a,b,C)^(1/2), and normalized interval Fourier coefficients are O(1/(1+min(a,C−a))). Summing the gcd factor by common divisors costs C^ε: at least one frequency is nonzero, so restricting it to multiples of a divisor d gives O(log C/d), and summing √d/d over divisors costs ≤τ(C). The zero frequency gives the main term.

For 2/3≤z≤2 the region H≤z consists of vertical intervals between clipped Lipschitz functions of u: x≥1−z/(2−u) and x≤z/(1+u). Divide u into K equal strips and sandwich each region with O(K) rectangles, losing area O(1/K). For z>2 the region is already the whole square. Summed over C, the errors are O(q/K+K q^(3/4+ε)); choose K≈q^(1/8). Thus the number of ambiguous reports is

    N(q) = (1/2) ∫_[0,1]² Σ_(C≤√(q/H(x,u))) φ(C) dx du + O_ε(q^(7/8+ε))
         = q/(4ζ(2)) ∫_[0,1]² 1/H(x,u) dx du + O_ε(q^(7/8+ε)).

The last step uses the elementary summatory totient estimate from Möbius inversion. Integrating first in x at the crossing x=(2−u)/3 and reflecting u gives

    ∫ 1/H = 2∫_1^2 log(3/v)/(3−v) dv
          = 2[Li₂(2/3)−Li₂(1/3)].

Each report contributes two ambiguous wraps, and the denominator is (q−1)/2. This gives the claimed constant.

## Finite check

Direct stopped-search enumeration and (1) give identical numbers of collision pairs on each of q=101, 1009, 10007, 100003, 1000003: respectively 13, 144, 1409, 14199, 141688. At q=1000003 the ambiguous wrap fraction is about 0.56675. The computation does not enter the proof.
