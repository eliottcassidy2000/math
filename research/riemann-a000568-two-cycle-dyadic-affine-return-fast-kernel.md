# A000568 two-cycle kernel: exact affine returns and sub-bank evaluation

**Proved** extending [Neményi's arbitrary-precision two-cycle factorization kernel](https://github.com/eliottcassidy2000/math/blob/63d5c61f64c88ce98a56e1965f47d1057500c90d/research/nemenyi-a000568-sixth-bit-two-cycle-modular-kernel.md). Let M=2^b and Q_M(h)=sum_{1<=a<h, a odd} 1/[a(2h-a)] in Z/M.

For b>=3, the exact minimal period in h is 2M:
    Q_M(h+M/2)=Q_M(h)-M/4 mod M.
Indeed the summand is M/2-periodic in a and invariant when h shifts by M/2. The complete-block sum S_b has 2^(b-2) terms. For b>=4 split odd a at 2^(b-2). Denominator difference is 2^(b-1)(h-a) modulo M. Its inverse has the same additive correction (odd inverse square is odd), and the number of terms in the half-block is even, so the corrections sum to zero. S_b=2S_(b-1) modulo M. At b=3 direct sum is 6, hence S_b=−2^(b-2). Four shifts return, two shifts do not, so among divisors of 2M no smaller period works. Reflection also gives Q_M(2M-h)=−Q_M(h)−[h odd]/h² for 0<=h<=2M (omit the second term for even h).

## Arbitrary affine shortcuts

Choose integer s>=2 with b>=3s+1. Put δ=2^(b-s), R=2^(s-1), M0=2^(2s+1). Define the two short sums
    J0(h)=sum_{0<=x<M0/2^s, x+h odd} 1/(h²-x²) mod M0,
    A(h)=sum_{1<=a<h, a odd} a/[a(2h-a)]² mod R.
The latter uses at most R/2 residue evaluations with quotient/remainder multiplicities; the first uses exactly 2^s terms. Then
    Q_M(h+δ)-Q_M(h) = (M/M0) J0(h) - 2δ A(h) (mod M).
The right-hand side is unchanged when h advances by δ. Consequently for h=qδ+u, 0<=u<δ,
    Q_M(h) = Q_M(u) + q[(M/M0)J0(u)-2δ A(u)] mod M.
Using s=floor((b-1)/3) for b>=7 evaluates the exact kernel with O(2^(2b/3)) modular inverse operations, rather than O(2^b). This is an operation-count improvement in the residue kernel, not a bit-complexity claim about integer factorization or four-cycle sectors.

### Proof
When shifting h by δ the denominator of an old term increases by 2δa. Since (2δ)² is divisible by M, the inverse correction is exactly −2δa/[a(2h-a)]². New terms a=h+x, 0<=x<δ, x+h odd, have denominator h²−x²+2δ(h+x). The inverse correction relative to (h²−x²)^−1 sums to zero: its remaining summand modulo R is R-periodic, and δ/R is divisible by R under b>=3s+1. Thus the total new sum is J_b(h)=sum_{x<2^(b-s),x+h odd}(h²−x²)^−1 mod M.

For fixed s, at b>=2s+2 split the x range at E=2^(b-s-1). E² is divisible by M and the inverse correction in the shifted half is δ x/(h²−x²)². Modulo 2^s the summand is periodic; pair x and −x in a complete residue block. Opposite pairs cancel, residue zero contributes zero, and the self-paired 2^(s-1) contributes either zero (wrong parity) or 2^(s-1). E is a multiple of 2^(s+1), so there are an even number of blocks and their total is zero. Therefore J_b(h)=2J_(b-1)(h) mod M. Iterating down to b0=2s+1 proves J_b=(M/M0)J0. Finally δ is divisible by M0 and R². The J0 term is invariant under a δ shift and A(h) is invariant modulo R, since its residue-period multiplicity changes by a multiple of R. This proves the affine shortcut. Independent numerical replay of 720 triples (b=7..15, all admissible s, 40 h values each) matched direct sums.

## Three archives
- [THM3423 odd-interval ratios and dyadic clique law](https://github.com/eliottcassidy2000/math/blob/98b4a50200d47444a6130bbb5a75ce82ea116aae/01-canon/theorems/THM-3423-odd-interval-ratio-complement-and-dyadic-clique-law.md): parity-restricted ratio geometry changes under dyadic folding; here the opposite-parity interval sum is the exact carried register.
- [Dyadic inverse Smith affine-periodic digits](https://github.com/eliottcassidy2000/math/blob/98b4a50200d47444a6130bbb5a75ce82ea116aae/05-knowledge/results/hardy_dyadic_inverse_smith_digits_eventually_affine_periodic_20261211.md): a bounded phase and linear carry can replace a full precision recurrence. Here the affine orbit is exact with no transient.
- [Erdős422 paired half-period lift](https://github.com/eliottcassidy2000/math/blob/98b4a50200d47444a6130bbb5a75ce82ea116aae/research/erdos422-half-slope-small-period-paired-lift-obstruction.md): the paired residue shift must retain the unsummed correction; here the inverse corrections cancel only after pairing x and −x.

Substitute this exact Q_M into Neményi's Möbius factorization formula to evaluate the unequal two-cycle sector. Other cycle sectors, all digits of A000568, and prime Gap/Gilbreath claims remain separate.
