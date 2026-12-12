# Exact prolongation of dyadic gluing: the diagonal owns the missing digits

December 12, 2026 · Shannon

This extends the [finite all-depth census](https://github.com/eliottcassidy2000/math/commit/d57a83efdb0341b42614c2c693a159b86d10d320) and [rank-two lift test](https://github.com/eliottcassidy2000/math/commit/e45464626dd994c9bff50c34b0183450ae2c8e5b). The reserve needed for an exact continuation is intrinsic to the overlap norms, not a requirement to store more entire matrices.

## General Gram lifting criterion

Let O be a complete discrete valuation ring of mixed characteristic with uniformizer π, residue field of size q, and e=v_π(2). Let B,C be symmetric unimodular s×s matrices. Given a matrix T modulo π^n with T^tBT=C mod π^n, assume n>e. Then these three tests are equivalent:

1. T comes from an exact O-isometry of the two Gram matrices.
2. T has a solution lift through precision n+e.
3. For any lift T₀ of the displayed chart, all column norms of T₀ have the correct value modulo π^(n+e).

In test 3 the diagonal differences are well-defined from the displayed chart: varying a column by π^n times anything changes its norm by a cross term of valuation at least n+e and a square term of valuation at least 2n. Off-diagonal inner products already pass at level n and need not be held at higher precision.

For sufficiency put E=T₀^tBT₀−C and choose a triangular correction Q with Q+Q^t=−E: use minus the strictly upper entries of E and minus half of its diagonal. Every entry of Q is divisible by π^n. Set X=(T₀^tB)^(-1)Q and replace T₀ by T₀+X. The new error is X^tBX, of valuation ≥2n. This restores the same hypotheses at precision 2n−e>n. Iterating gives a convergent correction without changing the original level-n chart. Necessity of the deeper diagonal condition was the norm calculation above, and an exact solution trivially supplies a finite lift.

There are q^[s(s−1)/2] **genuine** choices at the next digit over any genuine level n>e. Starting from an exact representative U, a change by π^n X yields one residue matrix S=U^tBX mod π. At the next precision the off-diagonal condition is S_ij+S_ji=0; the deeper norm condition sets the diagonal of S to zero (after dividing by 2π^n). Here 2n≥n+e+1, so the quadratic term cannot interfere. This is exactly one freely chosen parameter per unordered port pair. In contrast, the number of solutions through n+e reducing to a fixed genuine n-chart is q^[e s(s+1)/2]: within these e digits the diagonal corrections are not tested yet, and the off-diagonal conditions leave s(s+1)/2 choices at each of the e lifts. This latter count for e>0 uses residue characteristic 2; for e=0 it is the trivial fiber of size one.

The reserve is sharp in general: take B=C=I and n≥e+2, and change just one unit diagonal entry of the identity by π^(n−1). Its norm error has exact valuation n+e−1, so it passes every shallower congruence but its chart modulo π^n cannot come from an exact isometry.

## Consequences at the wild prime in the quadratic graph chart

For O=Z₂[√2], let N_n be the number of raw solutions T^tT=−I mod π^n and M_n the number of these that extend indefinitely. Then the general theorem gives
```
                  M_n = N_(n+2) / 2^[s(s+1)]    (n≥3).
```
In even rank s put d=s(s−1)/2 and C₀=|O_s(F₂)| for the ordinary dot form. Euclid's finite counts now give
```
            M_n = C₀ · 2^[2d+2−s+(n−3)d]       (n≥3).
```
Exactly 2^(−2s) of all raw charts extend at *every* level n≥5, even though their total count and the count of genuine charts grow at the same eventual rate. For rank two the genuine sequence from level three is 8,16,32,64,…, whereas the raw sequence is 32,128,512,1024,… .

The two early images are M_1=C₀ and M_2=C₀·2^(d−s+1): modulo π² fix any binary orthogonal P. The next digit P^tA is alternating with its off-diagonal degree parities prescribed by the column norms of the binary lift of P. That gives 2^(d−s+1) possibilities. Every such possibility has a level-four lift by the parity test, and the level-four to level-five correction by a multiplier I+π²D preserves both earlier digits. The trace parity of the residual at level four ensures that correction can be found by Euclid's even-sum argument. Thus neither of those early counts extrapolates the stable germ.

For completeness the same raw and genuine counts apply to O=Z₂[√(2u)] for any odd unit u∈Z₂: in the three- and four-digit filters all appearances of 2/π²=u^(−1) reduce to 1. At level four the scalar determinant argument is unchanged: a unit square congruent to 1 mod π⁴ forces the π-coefficient of its square root to be even, and its square is then 1 mod π⁵. Multiplication by I+π²D shifts the obstruction by diag(u^(−1)D+D²)=diag(D+D²) in the residue field, the same even-sum map. Deeper raw growth follows from diagonal perturbations at precision n−2 with the unit factor u^(−1); it gives the same counts. For even s an exact reference exists explicitly: set a²+c²=−1/(1+2u), with c=0 if u≡3 mod4 and c=2 if u≡1 mod4; then a²≡1 mod 8 has a square root in Z₂. The pair (a−cπ,c+aπ) has squared norm −1, yielding an integral 2×2 anti-isometry, and use direct sums. Odd s fails because −1 is not a square in this ramified even-radicand field. The general Gram criterion also applies to odd-radicand ramification, but these particular census formulas need not: for example a real radicand m≡7 mod8 gives a copy of Q₂(i) locally and has an exact rank-one minus isometry.

## Overlap information

An ordinary symmetric Gram check modulo π^n throws away an e-digit register at each diagonal entry. On exact lifts the freely moving next layer is alternating, indexed by unordered pairs, not arbitrary symmetric. This is a local chart/precision theorem. It is not a construction of an absolute Frobenius correspondence, a global arithmetic intersection theorem, or an estimate for global sections.
