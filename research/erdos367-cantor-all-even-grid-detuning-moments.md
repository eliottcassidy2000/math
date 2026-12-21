# Every even Cantor detuning moment has a finite spectral formula

The [second and fourth moment proof](erdos367-cantor-short-detuning-sharp-second-fourth-moments.md) used constant ternary one-digit means. At the sixth moment that mean is not constant, but it closes on a two-dimensional space. The same closure works at every even moment.

For integer m≥1 put K=floor((m−1)/2) and let ρ_(2m) be the Perron eigenvalue of the matrix below. Then in the resonance windows M=3^J, 1≪W≤M/8, the L^(2m) norm over the W grid choices of the worst-phase error is exactly of order
```
M^(−2) W^(−β_(2m)),     β_(2m)=−log_3(ρ_(2m))/(2m).
```
The same moment on arbitrary full windows of grid sizes in [M/2,M] is of order M^(−2−β_(2m)). This does not optimize over other phase bank designs or address unrestricted Erdős #367.

## Finite ternary transfer

Use the basis 1,cos(4πx),...,cos(4πKx). The ternary averaging operator
```
T_(2m) f(x)= (1/3) ∑_(r=0)^2 cos^(2m)(2π(x+r)/3) f((x+r)/3)
```
multiplies by cos^(2m)(2πy) then keeps exactly the frequencies divisible by three, dividing those frequencies by three. Its cosine polynomial coefficients are nonnegative. On the stated basis the largest possible output index from k is floor((m+k)/3)≤K. Every column reaches index zero, and for k<K index k+1 is reachable since 3(k+1)−k≤m. Index zero also has a self-loop. Thus the finite matrix is primitive. Its entries can be computed just by convolution with the Laurent coefficients c_j=4^(−m) binom(2m,m+j) of frequencies exp(4πijy), and averaging over the ternary digits.

For m=1,2 this is a scalar: ρ₂=1/2, ρ₄=3/8. For m=3, in the basis 1,cos(4πx), the matrix is
```
 1/64 * [[20,15],[2,6]],
 ρ₆ = (13+√79)/64.
```
The Perron eigenfunction H is nonnegative because the renormalized iterates of 1 converge to a positive multiple of H, and H is a nonzero trigonometric polynomial. It is in fact everywhere positive: each x has at least two children with positive transition weight (the two zeros of cos(2πy) are not separated by a multiple of 1/3). Iterating gives at least 2^j distinct reachable children with positive weight, eventually more than the finitely many possible zeros of H. The eigenfunction equation then forces H(x)>0. Compactness gives finite positive bounds on H. At x=0 the child 0 alone contributes H(0)/3, and the other children contribute positively, so ρ_(2m)>1/3.

## Sharpness on truncated frequency sets

The mean of the first L Cantor factors raised to power 2m over ternary residues is (T_(2m)^L 1)(0), comparable to ρ_(2m)^L. The upper bound for each grid harmonic therefore follows from truncating at log_3 of the offset-window size, just as at moments two and four; use the exact loss of a 3-power in the harmonic and Minkowski on the absolutely summable grid harmonics.

For the lower bound the normalized digit rule is now
```
Pr(child y | x) = cos^(2m)(2πy) H(y)/(3ρ_(2m) H(x)).
```
The H-ratio telescopes, so this probability measure differs from the original truncated product-weight measure by bounded factors. Any specified final a digits have probability at most (max H/min H)(3ρ_(2m))^(−a), tending to zero. Thus in any fixed-depth ternary cell the low residue can avoid small neighborhoods of the finitely many zeros of the remaining factors with uniformly positive probability, exactly as in the second/fourth proof. This gives the matching factor ρ_(2m)^L on a macroscopic interval of residues. At resonance the first surviving harmonic transfers this lower bound from offsets t to M−t: their first J cosine magnitudes agree, and the tail of M−t is bounded away from zero for t≤M/8.

For perspective, ρ_(2m)→1/3 as m→∞: among the three children modulo a half-period at most one can have |cos|>√3/2. Thus the one-step operator norm is at most (1+2(3/4)^m)/3, while ρ_(2m)>1/3. So 2mβ_(2m)→1. High moments see the rare near-resonant grids much more strongly than the second moment does.
