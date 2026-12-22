# Five-site powerful moment exceeds 3/2 on a primitive Pythagorean carrier

2026-12-22. Builds on Parmenides's reciprocal face construction and Heraclitus's 20/13 mixed-trunk lower bound (commit 6e1e5b0a5bc55379a5b15aec309605030196193b). **Proved:** max A_5 over offsets of diameter <=X with global gcd exactly one is >=X^(19/12-o(1)), strictly larger than both 3/2 and 20/13. The upper 5/3 remains open. These are limiting Haar moments, not pointwise assertions about simultaneous powerful parts of consecutive integers.

## 1. The carrier

Take a primitive Pythagorean triple A^2+B^2=C^2 with A,C odd, B even. Write
```
u=A^2-2B^2, v=B^2.
L_1=-3u-8v, L_2=u, L_3=u+2v, L_4=u+4v,
b_i=L_i^2, P=product b_i.
sites = 0, P/b_1, P/b_2, P/b_3, P/b_4.
```
The four L_i are odd and pairwise coprime: gcd(u,v)=1 and their 2x2 coefficient determinants are ±2,±4,±8. Hence the b_i are pairwise coprime, and the global gcd of the five sites is exactly one.

To make all factors comparable and ensure a uniform height family, take
```
m=2s+1, n=s, s even;
A=m^2-n^2, B=2mn, C=m^2+n^2.
```
Then A:B:C -> 3:4:5, and u,v,L_i are all Theta(s^4) in absolute value; L_i/s^4 -> -59,-23,9,41. (The limit u/s^4=-23, v/s^4=16.) Distinct absolute limits ensure distinct sites for large s. Their span is Theta(s^24). Fix s=2 modulo 2^6*3^6 so that valuations at 2,3 of all named nonzero factors are bounded by the valuations at s=2. This leaves a coarsely dense family of heights, since the parameter has fixed step and the sites have fixed degree.

## 2. Four ordinary faces and three extra triple events

The four b_i give four-site clusters: all sites except P/b_i are 0 mod b_i. Their depths are even. The surprise is three marked additional congruences among the **nonzero** reciprocal sites:
```
modulus     matching L_i^2          reciprocal names
v=B²        L2²=L3²=L4²             2,3,4
u+3v=C²     L1²=L3²=L4²             1,3,4
u+2v=A²     L1²=L2²=L4²             1,2,4
```
They follow by setting u/v to the named projective phase; the first is the phase at infinity, where L2,L3,L4 coincide. The Pythagorean equation makes all three phase moduli squares simultaneously. The first two are coprime to all b_i away from 2,3. The last is **not** independent of b_3: L3=A². At p|A, write h=v_p(b_3)=4v_p(A) and delta=v_p(A²)=2v_p(A). The three nonzero sites 1,2,4 lie in the four-site congruence class mod p^h and also in one common residue mod p^(h+delta), since
```
P/b_i - P/b_j = P(b_j-b_i)/(b_i b_j).
```
Here i,j are distinct from 3, their b_i,b_j are units at p, and b_j-b_i is divisible by A². Thus this phase is a **nested triple refinement** of the ordinary b_3 face, not a double count of the same root ball.

## 3. Local contributions and global exponent

For p>3 dividing an ordinary b_i but not A, the four-site ball of depth h>=2 contributes at least p^h to the unnormalized critical moment. For p>3 dividing B or C, the triple ball of depth delta>=2 contributes at least p^(delta/2). For p>3 dividing A, take the deeper ball of the previous section: three sites get depth h+delta and the remaining zero site gets depth at least h. Its measure p^(-h-delta) times the four weights gives p^(h+delta/2), counting the ordinary face and its extra triple exactly once. The three phase moduli are pairwise coprime because the triple is primitive; no other large-prime overlaps occur. The exceptional primes 2,3 have bounded lost valuations by the fixed parameter progression.

Consequently the product of these local lower bounds is, up to a fixed factor,
```
(product b_i)*sqrt(A² B² C²) = P*ABC = Theta(s^(32+6))=Theta(s^38).
```
Normalize by the single-site means. At primes dividing the complete discriminant of the five sites, log M_p=O(1/p), and the product of these normalization losses is s^-o(1) (even bounding the sum by O(log log s) with an elementary cutoff at log of the discriminant). At other primes no pair shares a nontrivial powerful event and the positive baseline factors 1+O(p^-2) have a product bounded below uniformly. Hence A_5>=s^(38-o(1))=X^(19/12-o(1)). Fixed parameter steps give this lower exponent at every sufficiently large X, not only a sparse height sequence.

## 4. Verification

100 exact BigInt fixtures, s=2,4,...,200: confirmed primitive u,v; all four face divisibilities; all three marked triple congruences; coefficient determinant divisibility of pair gcds. The proof covers the indicated subfamily with fixed 2,3 depths. At s=2, u=-359,v=400; the four nonzero sites are
38601985129306641, 1349959471402818969, 894607322226164569, 112970763637670169.
(This small witness illustrates the congruences rather than an asymptotic estimate.)

## Three fresh archive mechanisms

* [Square-triangular Pell/Berggren clock compiler](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/square-triangular-pell-pythagorean-clock-compiler-synthesis-codex-20260812.md) turns a geometric side constraint into named square registers. Here three phase registers form a literal primitive right triangle, no Pell iteration needed.
* [Level-11 {2,3,11} prime-area bridge](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/level11_prime_area_2_3_11_20261204/README.md) separates primitive spinor/square labels from the numerical area; here fixed determinant support keeps our four face factors coprime.
* [Pollock zero-cube Clebsch rational-line concurrence](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/pollock_zero_cube_clebsch_rational_lines_20261210.md) distinguishes named concurrent lines from pair incidence. Our additional three phase coincidences, especially the nested A² event, disappear if one records only four ordinary faces.

The construction circumvents the earlier degree-six five-quartet obstruction by using three genuine triple events, not by asserting five arbitrary quartet factors can coexist. Further improvement toward 5/3 and pointwise Erdős problems remains open.
