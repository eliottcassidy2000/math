# Prouhet gluing defeats every fixed moment cutoff on binary difference targets

Start with [Hadamard's actual-prime three-shadow trade](https://github.com/eliottcassidy2000/math/blob/9a5ff6117bf383d8d777ddf667b5f64633204574/research/hadamard-gilbreath-three-shadow-integral-trades.md). Let the old-shore tapes be A=(0,2,2,4,3), B=(0,2,3,2,4). At indices i=1,…,5 set b_i=i−a_i. The two row and column histograms and the full marked diagonal agree. Their binary curvature traces, meaning the absolute difference of |a_{i+2}−2a_{i+1}+a_i|, are 01 and 11. For physical half-offsets Mi+a_i with M large enough to make the tape strictly increasing, these are exactly the third absolute-difference rows.

## Glue copies without introducing a nonbinary seam

Between each pair of five-cell blocks insert the common three-cell tape G=(4,3,0). Each of AGA, AGB, BGA, BGB has a binary third row, respectively
```
0110011001
0110011111
1111111001
1111111111
```
A third-row cell depends on four raw sites, so these four checks certify *every* long concatenation. Complementing every A/B choice changes one cell in each two-cell internal trace and exactly three cells in each six-cell seam. For b blocks the Hamming distance is exactly 4b−3.

Use b=2^r blocks. The first tape chooses A/B by the parity of the binary digit sum of block j (starting at 0); the second makes the opposite choice. Both have N=8·2^r−3 raw sites and one cell on each marked diagonal. Use global b_i=i−a_i. If the single-block difference polynomial is F₀, the new difference is
```
F₀(x,y) ∏_{j=0}^{r−1} (1−y^(8·2^j)).
```
Indeed shifting a block by 8 shifts its column coordinate by 8, and the glue cancels identically. This is a Prouhet lift of Hadamard's six-cell switch, not just a parity approximation. It preserves all three original shadows. At (1,1), F₀ is a unit monomial times (x−1)(y−1)(x−y). Each new factor vanishes simply over Q. In the variables u=x−1, v=y−1, the first nonzero homogeneous term has degree r+3. Thus the two boards agree exactly on **every** polynomial moment of total degree ≤r+2, yet the binary rows differ in 4·2^r−3 places. They are separated at order r+3. This works with 0/1 boards and one marked site per diagonal, not only signed or fractional arrays. Direct integer coefficient and row checks agreed for r=0,…,7 (up to 1,021 sites).

The r=0 example is verified on actual consecutive primes in Hadamard's note. For all r, realization on consecutive primes after one common odd dilation is **conditional on Dickson's conjecture**: choose drift M≥5 and C the odd primorial through N. Each of the two sets of offsets 2C(Mi+a_i−a_1) is admissible because primes ≤N see one residue and larger primes cannot see all residues. For each omitted even offset choose a distinct guard prime beyond the span, and fix the odd starting residue by CRT to kill omitted sites without touching designated offsets. Each resulting linear-form family remains admissible. Apply Dickson separately to both families. The rows become binary only after dividing by C (or 2C on the unscaled prime tape). No unconditional large-prime claim and no leading-wall conclusion.

## A complete marked replacement, and its cost

The full rectangular integral-lattice argument is an instance of [Hajdu and Tijdeman's algebraic discrete tomography](https://math.unideb.hu/sites/default/files/inline-files/disctom8.pdf). On a k by l integer board the difference at equal three shadows is FQ, with F=(x−1)(y−1)(x−y), deg_x Q≤k−3, deg_y Q≤l−3. Write Q(1+u,1+v)=Σ q_(i,j) u^i v^j. A complete extra bank is the mixed binomial marks Σ binom(a,i+2)binom(b,j+1) at 0≤i≤k−3, 0≤j≤l−3. On a difference board these marks are q_(i,j)−q_(i+1,j−1). Process increasing j and treat out-of-range terms as zero. The map is triangular with diagonal 1, so the bank recovers Q integrally, even over every residue ring when restricted to the integral trade lattice reduced there. Fewer integer-linear marks cannot separate every unrestricted integer difference by rank. This latter minimality does not hold as stated for finite 0/1 sets, where one arbitrarily large weighted integer read can encode a whole board.

At degree cutoff T, the residual trade rank is the number of pairs in that rectangle with i+j≥max(0,T−2). This follows from homogeneity of uv(u−v) and no zero divisors at the first nonzero homogeneous term over Q. Thus the first universally sufficient degree for k,l≥3 on the unrestricted trade lattice is k+l−3. The single cubic mark is exactly its first rung; high-order cancellation can recur inside actual binary-shaped tapes, as the gluing shows.

## Why an unchanged copy cannot simply use unit scale

There is a mod-3 obstruction to the two whole tapes both being prime at undilated scale, even if they are allowed independent drifts and starting residues. On one five-site block, both A and B occupy all three residues of Mi+a_i if M is 0 or 2 mod 3 (use local zero-based i). Thus each drift must be 1 mod 3. In that class A misses residue 2 and B misses residue 1. The first two Prouhet blocks have orders AB and BA. With any common block placement and old-shore translation at the second site, let h be the resulting phase shift of the second block relative to the first at mod 3. In AB one needs 1+h=2, whereas BA needs 2+h=1. They cannot both hold. In particular a unit-scale search cannot succeed merely by replacing the common glue or changing its length. One needs another trade, or a change of orientation/labels that genuinely alters the blocked residue. This obstruction assumes the designated primes exceed 3; it is specific to copies of these two fixed blocks.
