# Triple Sierpiński overlaps give a triangular symbol and exact invisible modes

[Hadamard's pairwise collision](https://github.com/eliottcassidy2000/math/blob/4ec25fdd5ff32b69cbad35b7b6b464a6479d9362/research/rule90-three-overlaps-pairwise-k4-record-incomplete.md) shows why the sitewise two-hit register must be passed into the next K4 gate. The accumulated triple overlap itself has a simple triangular-lattice transform. Unlike the [pair symbol](https://github.com/eliottcassidy2000/math/blob/3718b83d9114c09f3a01470a2b43d40e66ecaca4/research/rule90-k4-sierpinski-overlap-gram-sharp-energy.md), it has exact spectral zeros; we classify and repair them.

## Triple counts as a triangular digit product

For sheared Rule 90 define (f_t(x)=1) iff x is a binary submask of t. For signed offsets (d,e) set
```
T_m(d,e) = ∑_(0≤t<2^m) ∑_x f_t(x) f_t(x+d) f_t(x+e).
```
Then its Laurent series is
```
∏_(j=0)^(m−1)
 [3+z^(2^j)+z^(−2^j)+w^(2^j)+w^(−2^j)
    +(zw)^(2^j)+(zw)^(−2^j)].
```
For each digit the occupancies 000 and 111 both have displacement (0,0), of weights two and one respectively. The six remaining occupancies are the six directed triangular-lattice neighbors: ±(1,0), ±(0,1), ±(1,1), of weight one apiece. The exponent uses a signed sum of the digit differences, so ordinary carry aliasing in the final displacement is retained by coefficient extraction. This is an all-age count, not a product approximation at a fixed time.

On the unit torus the single factor is exactly |1+z+w^(-1)|². The triangular step set appears here because three named positions give two differences and three pair directions; it is not a claim about a geometric embedding of the whole integer array.

## Cyclic rank defect and a one-twist repair

Fold T_m periodically on the N-by-N array of displacement bins and convolve a signed input on that torus. For m≥1 put g=gcd(N,2^(m−1)). The nullity is zero if 3∤N and **2g²** if 3|N. To see this, a single factor vanishes iff z=w=ω or z=w=ω² for a primitive cube root ω. After the j-th dyadic rescaling this becomes z^(2^j)=w^(2^j)=ω^±. The zero sets are nested in j, since squaring swaps the two cube roots. At the last scale each prescribed primitive cube root has g inverse images in the N-th roots when 3|N and none otherwise. Fourier diagonalization therefore gives the exact nullity.

The unrepaired triple kernel is real and positive semidefinite; any missing mode is a true loss in these summed data. A second real weighted read, with weights cos(2πd/N) on the first displacement, restores *all* modes. On frequencies this averages the same nonnegative multiplier shifted by ±1 in its first coordinate. Every original zero has its two frequency indices equal modulo N/g. Translating just the first index by ±1 cannot preserve that equality, since N/g is divisible by three whenever there are zeros. Thus the sum of the two convolution multipliers is strictly positive at every frequency. Twisting changes the marked read, not the unweighted overlap data.

There is also an exact order-of-vanishing statement on the continuous torus. At a zero let j₀ be the first scale that hits the equilateral pair. Every scale from j₀ onward contributes a positive-definite quadratic leading term in the two local real coordinates (the two complex differential directions of 1+z+w^(-1) are independent over R at the cube roots). The multiplier vanishes to order exactly 2(m−j₀). In particular every displacement moment of total degree below 2m misses a mode already resonant at the first scale; at degree 2m a nonzero directional moment detects it. A genuine twist bypasses this long Taylor delay.

Three earlier archive connections: [Hadwiger–Nelson Eisenstein components](https://github.com/eliottcassidy2000/math/blob/3649167a5808803a39d7bdef0c399379861f0b3a/05-knowledge/results/lagrange_hadwiger_eisenstein_components_unique_three_color_20261210.md) separate three directions by an explicit residue phase; [the stretch-eight honeycomb](https://github.com/eliottcassidy2000/math/blob/3649167a5808803a39d7bdef0c399379861f0b3a/05-knowledge/results/hadamard_honeycomb_stretch_eight_lattice_minimum_20261211.md) distinguishes neighbor incidence from area counts; [the six-site determinant read](https://github.com/eliottcassidy2000/math/commit/eba8c1f3e4a4ab3f84768a05644cef44538631b9) keeps triangular and hexagonal aggregate information separate. The vanishing and repair above are exact for these marked Rule 90 counts, not a Gilbreath wall exclusion or an arithmetic descent theorem.
