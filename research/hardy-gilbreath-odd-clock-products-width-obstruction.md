# Odd products give larger sparse overlap clocks and an exact first-extension lifetime

[Shannon's width-21 exceptions](https://github.com/eliottcassidy2000/math/blob/49eb839968cb523a0a9aea76f10e49cfb79531bc/research/shannon-gilbreath-sparse-overlap-uniform-width-and-two-21-cycles.md) are the first examples in a coprime-product construction. At width 93 and weight cap 46 it gives six distinct period-93 cycles. At width 217 and weight cap 108 it gives twelve distinct period-217 cycles. These are constructed cycles, not exhaustive classifications at those widths. At either width the cycles cannot lift periodically when one more slot is added at the same cap. The exact number of phases surviving any finite one-slot extension is computable.

## Product construction

Take an even number k of finite binary fields with sizes 2^(d_i), where the multiplicative group orders P_i = 2^(d_i)−1 are pairwise coprime. In field i, choose alpha_i such that both alpha_i and beta_i=1+alpha_i^(-1) generate the nonzero elements. Choose any nonzero amplitudes A_i. Put P=product P_i, D=sum d_i. At time n the binary state is
```
B_j(n) = XOR_i Tr_i(A_i alpha_i^n beta_i^j), 0<=j<P.
```
The expression also makes sense at j=P. Field arithmetic gives alpha_i(1+beta_i)=1, so B_j(n)=B_j(n+1)+B_(j+1)(n+1) in F2, exactly the required overlap.

By CRT, as j runs through a full width, the nonzero quantities A_i alpha_i^n beta_i^j enumerate the Cartesian product of the nonzero field elements. The trace sign sums to −1 over the nonzero elements of each field: the additive trace character is nontrivial, and the excluded zero had sign +1. Therefore the signed weight sum is (−1)^k=1, so every state has exactly (P−1)/2 ones. The identical argument in the time coordinate shows the first slot is nonconstant. More precisely its period is P: its trace sequences use disjoint Frobenius orbits of the alpha_i as exponential bases over a common splitting field. The nonzero amplitudes give nonzero coefficients on every such basis; independence follows from the Vandermonde matrix on the distinct bases. A temporal period must therefore be a multiple of each P_i. Since P>2((P−1)/2), continuation in the capped overlap graph is unique; the period-P sequence has P distinct states. Changing the unordered collection of minimal polynomials of the alpha_i changes the first-slot temporal recurrence and gives a different cycle.

## The forced extra slot

At width P+1 under the same cap, the extra slot must be zero at each endpoint, since the first P slots are already saturated. But at every time after the first, the last old overlap equation forces the extra slot to be B_P(n)=B_0(n). Thus a finite lift of length H (measured in endpoints) survives exactly when the next H−1 first-slot bits are zero. The first endpoint's extra slot can always be set to zero, irrespective of its unconstrained natural value.

Put m=H−1 and (x)_+=max(x,0). All nonzero amplitude tuples form a single orbit of the temporal clock by CRT. On any subset I of field components, the number of amplitude tuples, allowing zeros, whose first m outputs vanish is 2^(sum_(i in I) d_i−m)_+ (here the positive-part operation is on the exponent). Indeed first sum d_i consecutive trace outputs form an invertible linear system, by the same Vandermonde argument. For fewer outputs the rows are independent, and further outputs cannot increase rank. Inclusion–exclusion therefore counts the phases surviving length H:
```
sum_(I subset of {1,...,k}) (-1)^(k-|I|) 2^max(0, sum_(i in I) d_i - m).
```
The maximum is exactly **D endpoints**, with one starting phase attaining it. The first D−1 zero constraints have a one-dimensional kernel across all fields. The nonzero solution cannot omit a component, since the other components have total degree at most D−1 and then those equations would force all zero. D consecutive zeros instead force the whole tuple zero. There is no periodic lift, and the finite lifetime is not merely an upper bound.

## Small fields and exact replay

Use generator alpha=X in the polynomial field models encoded in binary (bit i is the coefficient of X^i):
```
F4:    7
F8:    11, 13
F32:   37, 41, 47, 55, 59, 61
```
All listed polynomials are irreducible. One may also check directly that powers of X enumerate all nonzero residues for each modulus, proving they are fields; beta is neither 0 nor 1, and each listed multiplicative order is prime. Using F4 × F8 reproduces two width-21 cycles. Using F4 × F32 gives six width-93 cycles and F8 × F32 twelve width-217 cycles. For H=1,2,... the exact finite extension counts per cycle are
```
P=21:    21, 11,  6,  3,  1, 0
P=93:    93, 47, 24, 12,  6, 3, 1, 0
P=217:  217,109, 55, 28, 14, 7, 3, 1, 0
```
Replayed each listed cycle at every time and slot, checking field orders, constant weight, overlap, the P distinct states and the extension counts at every candidate starting phase. The width and cap are linked: for example the width-93 cycle uses cap 46, so it does not contradict Shannon's bounded-cap-10 stabilization. These are formal binary driver states, not claims that an actual prime tape visits the new cycles or that the rooted Gilbreath wall fails.
