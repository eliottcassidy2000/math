# The doubling collar mixes over growing odd wheels

For the [doubling collar](https://github.com/eliottcassidy2000/math/blob/df9b61f0ff8fa1e24527cbb4613707a7fb35c276/research/gilbreath-doubling-collar-binary-ruler-and-height-law.md) at threshold h≤w−2 write n=w−h−2. There are 2^n equal-length safe bands with centers
```
a + 2^(h+2) i - 2 popcount(i),  0≤i<2^n,
a=2^(h+1)+w-h-3.
```
Choose one center uniformly among those bands. For **any odd wheel modulus m≥3**, its residue distribution has total variation distance from uniform at most
```
min(1, sqrt(m−1)/2 * cos(pi/16)^floor(n/L)),   L=2+ceil(log2 m).
```
This is uniform over h, and in particular gives mixing for odd moduli with log m=o(sqrt(n)). The same bound applies when sampling a safe input uniformly from the complete bands. Restricting their union to the natural interval [0,S] adds at most h divided by the total complete-band size to this error, since exactly h rightmost points were removed. Thus one gets joint wheel/height-threshold counts at a growing modulus, not just a fixed-modulus limit.

## Fourier product and escape

For t≠0 modulo m put α=2t/m modulo one. Writing i in independent bits, the absolute value of the t-th Fourier coefficient of the center is
```
product_(j=0)^(n−1) |cos(pi * α * (2^(h+1+j)−1))|.
```
In any L successive factors at least one has distance from an integer exceeding 1/16 in its cosine argument before multiplication by pi. Otherwise write y_j=2^(h+1+j) α on the circle. All y_j in the proposed block lie within 1/16 of α. Since y_(j+1)=2y_j, any pair of consecutive such inequalities yields ||α||≤3/16. Consequently every y_j is within 1/4 of zero. While this holds, distance from zero doubles exactly at each step. Because m is odd, none of the y_j can be zero and the first distance is at least 1/m. The L-fold run is impossible: 2^(L−1)/m>1/4. Therefore each complete block contributes an absolute factor at most cos(pi/16), and finite Fourier Parseval plus Cauchy–Schwarz give the displayed variation bound.

Choosing a uniform point in a complete band adds an independent uniform offset to the sampled center. Convolution cannot increase distance from uniform. The odd-modulus restriction is substantive; the centers have common parity, so the full center law cannot mix modulo even m.

## The ruler mark survives, but is asymptotically independent of odd residues

Number each gap by the index i of its left band. For any k<n, conditioning on v₂(i+1)=k fixes exactly the first k bits to 1 and the next bit to 0. All n−k−1 remaining bits are independent and fair. The Fourier proof applies without change after dropping the fixed factors. Hence for every fixed k the residue of the left center is asymptotically uniform in the same growing-modulus regime, independently of the gap length 1+2k. For the unconditioned distribution the discarded tail k≥K has mass at most 2^(−K)/(1−2^(−n)) when sampling only actual gaps, so this can also be made into a joint variation estimate by truncation. A large modulus can distinguish deliberately marked center positions, but a fixed odd residue cannot asymptotically bias these model gap lengths.

The escape argument is a statement about finite translates inside a doubling-fold model. It gives no distribution of the actual next consecutive-prime half-gap, no prime tuple realization, and no transfer from a finite wheel to the genuine prime-2 wall.
