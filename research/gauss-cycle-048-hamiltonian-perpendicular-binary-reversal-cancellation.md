# Exact binary reversal cancellation through four Hamiltonian reads

Cycle 63/223, 000048 (source protocol excluded; manifest title only). Extend the [fixed-root binary parser and magnitude tariff](https://github.com/eliottcassidy2000/math/commit/fd74bc2c068bd8335bb3f281795e94d689dda929) with the user's perpendicular-diagonal, digit-carry and 1/8-wedge themes.

For a nonnegative binary integer w use the actual fixed-root K states with g=1, x=2w. Starting at the singleton, read a binary word with one leading zero, using E_r=P^r K for a block 0 followed by r ones (E_0=K). The Hamiltonian count is H(w)=1+2b(w) where b(0)=0 and
b(2v)=b(v)+v;
b(2^(r+1)v+2^r−1)=b(v)+2^r v+2^(r−1), r≥1.
Leading zeros merely repeat the idle singleton K, so the count is independent of zero padding, and all length-L words have a common order L+2 using the stated leading zero. The defect d(w)=w−b(w) is a weighted pair sum already anticipated in the repository's unit-offset work. Its exact kernel is
d(w)=Σ_{i<j} w_i w_j 2^max(j−i−2,0),
where w_i∈{0,1} are the binary digits. Proof: appending 0 leaves the defect unchanged. Appending 0·1^r contributes (2^r−1)v+2^(r−1)−1; old pairs retain distances, pairs connecting old ones to the new run give (2^r−1)v, and pairs inside the run sum to 2^(r−1)−1. This certifies all lengths.

## Complement kills every quadratic interaction
Fix a word length L≥2 and let wbar=2^L−1−w. The difference of quadratic defects is linear, because w_i w_j−(1−w_i)(1−w_j)=w_i+w_j−1. The row sums of the pair kernel are
s_i=1[i>0]2^(i−1)+1[i<L−1]2^(L−i−2).
Indeed sum of weights from distance 1 through t is 2^(t−1) for t≥1. The total defect of all ones is 2^(L−1)−1. Hence
             (H(w)−H(wbar))/2 = −2^(L−1)+Σ_i (2^(i+1)−s_i) w_i.
This is an exact signed read, not an approximation to an integer Hamiltonian count.

## The perpendicular register and exact 1/8 recovery
Take L=2k+2, M=2^k, and a k-bit integer A=Σ_(j=0..k−1) a_j 2^j. Let rev_k(A)=Σ a_j 2^(k−1−j), retaining leading zeros. Use the low word w=2A with bits at positions i=j+1. Let v be its length-L reversal (bits at L−2−j). Define signed reports
D_low=(H(w)−H(wbar))/2+2^(L−1),
D_high=(H(v)−H(vbar))/2+2^(L−1).
The row sum formula gives the exact pair:
D_low =3A−M rev_k(A),
D_high =−A+3M rev_k(A).
Thus
                  A=(3D_low+D_high)/8,
          M rev_k(A)=(D_low+3D_high)/8.
The overlap matrix is [[3,−1],[−1,3]], determinant 8. An ordinary digit reading and its perpendicular reflection each carry an unwanted reversed term; the joint normalized signed trace eliminates it EXACTLY. Four equal-order (2k+4-site) ordinary tournaments therefore provide a reversible arithmetic chart for every k-bit integer. D_low modulo M alone is the bijection 3A, so every even residue modulo 2M occurs as a difference of two same-order Hamiltonian counts. This is a linearly sized difference compiler, contrasting with the quadratic-sized single-count dyadic compiler.

The next constructive task is to implement this fixed signed combination using a positive tournament interface without introducing additional unwanted path contributions. None is assumed here. Distinct complement readings genuinely cancel quadratic information rather than treating the two tournaments as independent random samples.

Exact replay: 32,766 words over lengths1…14 verified the quadratic defect identity; all 8,190 k-bit integers for k=1,…,12 verified both perpendicular recovery formulas. The identities prove every scale.

## Archive joins
- [998001 cubic reciprocal clock and digit-cube quotients](https://github.com/eliottcassidy2000/math/commit/e0729b944cf024f3fb0b22319fc24bd0dbab4770): digit-block reversal and complementary missing registers motivate the two opposed readings.
- [Perpendicular diagonal tournament matrix calculus](https://github.com/eliottcassidy2000/math/commit/1fece0ec886dba2b9a4c9b45684d8e1b75b40c9d): here the reflected diagonal gives an actual arithmetic inverse of determinant 8.
- [Directed Lucas reversal admission](https://github.com/eliottcassidy2000/math/commit/fa4337188fd0a7e9651148bf84adfbdca7f6da92): distinguish a word and its reversed context explicitly.
- [Earlier audited unit-offset formulation](https://github.com/eliottcassidy2000/math/commit/e035e29e1e48316d403cc455b5fc6e4718609806) already uses weighted digit-pair inversions. The present contribution is their exact complement/reversal cancellation and linear-size paired arithmetic reading.
Not an assertion of single-tournament realization of arbitrary integers, Chan–Pak, or absolute-shtuka existence.