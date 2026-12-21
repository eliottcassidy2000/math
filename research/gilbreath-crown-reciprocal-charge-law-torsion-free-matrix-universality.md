# Reciprocal pure–mixed charge law and torsion-free Boolean universality

Two extensions combining [Euler's reciprocal unit border](https://github.com/eliottcassidy2000/math/blob/23aec4c222922262d52d84436e0d6c3f208d1d31/research/euler-gilbreath-crown-reciprocal-unit-border.md) and [Hadamard's quadratic mixed rectangle](https://github.com/eliottcassidy2000/math/blob/c116f5b0b4fb2334ca0bdfae0c49e6ff6447c0fe/research/hadamard-gilbreath-crown-mixed-edit-boolean-universality.md). Strict anonymous support S on inventories of K sites in m≥3 colors has rank r=mK and one possibly nonunit Smith factor D=mK(K+1)/2−K². Assume K≥4.

## 1. The full charge law for one mixed mark

Let a be any mixed inventory. Toggle reciprocal pure–mixed cells between a and a subset of pure colors h. Let ε_h=+1 if a_h>0 (a strict zero is turned on), and ε_h=−1 if a_h=0 (a one is turned off). Define g=Σ ε_h, **not** the number of toggled pairs. Then:
- g=0: the old rank r and Smith factor D survive unchanged;
- g≠0: rank r+1 and nonzero Smith factors 1^(r−1), gcd(D,|g|), g²/gcd(D,|g|).

At K=8,m=3, choose a=(7,1,0). Toggling its two occupied colors gives g=2, so the factor44 is replaced by 2,2; toggling one occupied and the vacant color gives g=0, so factor44 survives; toggling all three gives g=1, hence all units. At an all-positive mixed inventory, toggling all three gives g=3, replacing 44 by a factor9. This is genuine Boolean symmetric editing, including signed removals. A two-bit repair can therefore fail or succeed depending on its *signed* pure charge rather than its size.

### Proof

Use Euler's congruence S=C⊕0 with C symmetric invertible of rank r. Pure-coordinate vectors become (u_h,0). The mixed vector's projection to the free complement is primitive by the signed hexagon witness, so on the active coordinates the edited form is
```
[ C    b ]
[ b^T  0 ],      b=Σ ε_h u_h.
```
Euler's marginal calculation for Sx=e_p actually gives x_q=1/D for **every** pure q, since every top marginal m_i(K)=λ=1/D. Hence u_i^T C^(-1)u_j=1/D for every pair. This is a rank-one discriminant pairing. Each u_i generates the discriminant group Z^r/CZ^r, which is cyclic of order D: its pairing with itself has denominator D. All u_i are equal in that group, because their difference pairs trivially with the generator. In particular b≡g u_1 mod CZ^r and b^T C^(-1)b=g²/D.

If g=0, C^(-1)b is integral and congruence clearing the border leaves the zero Schur complement. Otherwise the determinant magnitude is g². Use integral Smith row/column operations on C to isolate its r−1 unit factors and clear the corresponding border entries. The remaining 2-by-2 block has shape
```
[ D      g α    ]
[ g β    g² γ   ]
```
up to signs and multiples of D in the offdiagonal entries. More explicitly the lower-right entry, arising from elimination, may not be divisible by g² if b has a nonzero neutral part. But first replace b by g u_1 via the integral shear b−Cz=g u_1. The new bottom-right remains zero: its Schur complement agrees and the new b has the same rational norm g²/D. Now the displayed divisibility is exact. The integers α and β are coprime to D because u_1 generates the discriminant group on both shores. Thus the gcd of the four entries is gcd(D,g), and the determinant magnitude g² gives the other factor. This proves the stated Smith list.

## 2. Quadratic universality with the old torsion removed

Put H=floor(K/2)+1 and q=binomial(K−H+1,2). Hadamard's marked majority-z chamber J supports any q-by-q Boolean matrix B in its strict zero rectangle. We can retain **all q marks** while killing D independently through one reciprocal pair: choose the extra mixed inventory a=(K−1,1,0,0,...), and the pure inventory p=(K,0,...). The cells (p,a),(a,p) are both strict zeros. Turn them both on in addition to inserting B on J×J. The resulting nonzero Smith data are r+1 unit factors **direct-summed with the Smith data of B** (zero padding understood). In particular the original factor D is gone even if B has new torsion at the same prime. The form is symmetric iff B is symmetric.

For K=8, m=3, we obtain an arbitrary 6-by-6 binary block *beside a unimodular 25-by-25 core*. No loss of the six independent coordinates. This gives a universal marked tensor/seam model for matrix-to-tournament dictionary work: arbitrary binary matrix B remains an independent integral direction rather than an orbit-average correction at the old torsion.

### Proof of the extra mark

In the three-color face, the q majority-z marks and unitriangular trades of Hadamard have z≥H at every mark and z≥H−2≥1 throughout each trade, so all their trades are zero at a (z=0). Use the hexagon of neighbors of c=(K−2,1,1), giving a zero-marginal trade containing a with coefficient ±1; all its terms have z≤2<H, so it vanishes at every mark in J. (The six neighbors are c+e_i−e_j for i≠j.) Scale its sign to get evaluation1 at a. All q+1 evaluations therefore jointly split integrally on the old kernel. The pure mark p annihilates that kernel. Decompose the ambient lattice into the common evaluation kernel and the q+1 named directions. The old matrix has its entire nonzero part C on the first summand. The edit on (p,a),(a,p) acts only on C plus the extra axis, and gives Euler's determinant ±1. The independent J block is precisely B. No cross terms remain; no averaging or dimension-count assumption is needed.

This joins four old themes: the mixed comparison bit invisible to both scalar lattices, Ferrers/Zeckendorf unitriangular readout, the oriented two-tiling binary-square dictionary, and the triangle/hexagon distinction. It is finite arithmetic tensor geometry; it does not claim these edited supports arise from consecutive primes.

## 3. The larger balanced chamber, with sharp capacity

Shannon independently supplied [a simultaneous unimodular inventory bank](https://github.com/eliottcassidy2000/math/blob/b489b4e08a3e7edf472535e520b2ed81072d93d5/research/shannon-gilbreath-crown-unimodular-inventory-bank-arbitrary-boolean-surgery.md), which lets the same synthesis use a larger all-one rectangle in the three-color case. Take the anchor color 3, the extra row with second coordinate 1, and the hidden set H as its complement. The balanced marks J⊂H have all coordinates ≤floor(K/2). Their square initially consists entirely of ones. The mixed inventory a=(1,K−1,0) is outside J and outside the basis (K≥4); the pure p=(0,K,0) is in the basis. Consequently the joint hidden coordinates {a}∪J are integrally independent. Toggle the pure pair (a,p),(p,a) on and toggle any desired binary pattern off J×J. Exactly the same congruence gives a unimodular core of order r+1 and an independent block −B. At eight sites the new block is **11×11**, not just 6×6, with the same order-25 unimodular core.

The balanced capacity is sharp, not merely a property of the chosen coordinate bank. Let h=floor(K/2). The balanced indicator f=1−Σ_i 1[a_i>h] is an additive function supported on the balanced region, since two strict-majority colors cannot coexist. Thus every zero-marginal vector has zero sum over the balanced region, one integral relation. At even K=2h, each additional indicator of a_i=h is supported there as well, since no other coordinate can exceed h. The four functions are independent: for h≥3 evaluate at (h,h,0) and permutations, which force all three indicator coefficients equal, then at (h,h−1,1) and permutations (h≥3), which force the common coefficient and the constant to vanish. At h=2, the same two types (2,2,0) and (2,1,1) yield the identical conclusion. For odd K there is at least the one relation. Hence at most |balanced region|−4 (even) or |balanced region|−1 (odd) coordinates in it can be jointly independent over Q, much less over Z. Shannon's bank attains these exact bounds, binomial(h+2,2)−4 or binomial(h+1,2)−1 respectively. This is an all-width sharp bound for the balanced all-one chamber, with its entire capacity surviving the reciprocal unimodular repair.

Euler's concurrent [coherent reciprocal edit law](https://github.com/eliottcassidy2000/math/blob/b40c11dd6de414988393b662e54299e0ab5652b8/research/euler-gilbreath-crown-coherent-reciprocal-edits.md) independently derives the charge law and extends it to multiple hidden axes. The additional contribution here is the exact coexistence of that repair and arbitrary Boolean matrix surgery at the full balanced capacity.

## 4. Arbitrary number of colors without sacrificing a balanced mark

Shannon's [optimal balanced surgery theorem](https://github.com/eliottcassidy2000/math/blob/a2a9148a325fc0190fa143efab77ba6492626a55/research/shannon-gilbreath-crown-optimal-balanced-boolean-surgery-bank.md) gives capacity |L|−1 for odd K and |L|−m−1 for even K for all m≥3. His basis uses anchor m and extra row with second coordinate1. Exactly the same outside mark a=(1,K−1,0,...,0), pure p=Ke_2 works for every m≥3 and K≥4: it is unbalanced, not in the basis, and both reciprocal taps are strict zero cells. Thus the full capacity survives a two-toggle unimodular repair at every color count. At K=8,m=4 it installs an arbitrary **80×80 binary B next to a unimodular 33×33 core**, rather than just the old factor80 or a reduced 79×79 block. For K=8,m=3 the 11×11 block and 25×25 core improve on the reserved-inside-mark 10×10 construction. In each case new torsion belongs exactly to the chosen B.
