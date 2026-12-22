# Alternating repunit Ferrers fibers: exact all-radix carry threshold

2026-12-22. Extends [the 9091/9901 binomial fibers and finite m19 carry witnesses](https://github.com/eliottcassidy2000/math/commit/8d8b76c4a2db2f03e0da439dd8752df149c575fa) to an all-lane theorem. The central-product plateau ends at m=2b−1 for every r>=2, and at m=2b+1 for r=1, where b is the digit radix (decimal b=10 gives 19 and 21).

## Weighted residue fibers

Let b>=2, r>=1, m odd, and B=b^r. For a residue modulo B+1, define its fiber mass
```
F(t)=sum_(k_0,...,k_(r-1) in [0,m]; sum k_i b^i ≡ t mod B+1)
       product_i binom(m,k_i).
```
This is the alternating-block Ferrers factorization obtained by complementing all negative blocks in the original common-grid calculation. In decimal its maximum is exactly the common-grid occupancy for (B^m+1)/(B+1). The purely combinatorial fiber statement here works for every integer radix b.

Write A_b(m)=max over residues d mod b of sum_(k≡d mod b) binom(m,k), and C_m=binom(m,(m−1)/2). We first prove the uniform bound
```
C_m^r <= max_t F(t) <= A_b(m)^r.
```
The lower is any central lane vector. For upper we use actual signed carry boundary.

Represent t by r radix-b digits d_i for t=0,...,B−1, and represent the last residue B by −1 (d_0=−1, other digits zero). Choose an integer C>=ceil(m/(b−1))+2 and let carry states be c∈[-C,C]. A weighted transition matrix for digit d is
```
T_d(c,c')=binom(m,d+b c'−c),  binom=0 outside [0,m].
```
All possible carries stay in this range, since |c'|<=(m+C+b−1)/b<=C. A residue solution with sum k_i b^i−t=j(B+1) has exactly the boundary c_0=−j,c_r=j, with unique integer carries by the relation k_i+c_i=d_i+b c_(i+1). Its |j| is within C. Thus the exact fiber mass is the anti-trace
```
F(t)=sum_c (T_(d_0)···T_(d_(r−1)))(c,−c).
```
This is the reflected return, not an ordinary trace.

When m>=b−1 each transition row has positive sum, at most A_b(m). Normalize each row to probability, giving kernel P_d. Each row distribution is stochastically increasing in c: for c<c' the ratio of overlapping binomial weights binom(m,k−(c'−c))/binom(m,k) is increasing in k (successive ratios binom(m,k−1)/binom(m,k)=k/(m−k+1)); the shifted supports preserve the same order. Equivalently the binomial kernel is TP2 and its normalized rows have monotone likelihood ratio. Products P=P_(d_0)···P_(d_(r−1)) preserve stochastic monotonicity: use the common uniform quantile coupling at each step.

For a stochastically increasing kernel on an ordered finite set, couple its output from all inputs by one common uniform quantile. The resulting map c↦Y_c is nondecreasing. The equation Y_c=−c can have at most one solution, since its right side strictly decreases. Taking expectation gives sum_c P(c,−c)<=1. Finally T_d<=A_b P_d entrywise and all entries nonnegative, proving the upper bound. If m<b−1, distinct digit vectors have distinct weighted sums between 0 and m(B−1)/(b−1)<B, so the same bound is immediate (A_b=C_m).

## Exact threshold of the binomial residue row

Write m=2s+1. For m<=2b−3 we have b>=s+2. A residue mod b can contain at most two possible k-values, and if two, use binomial symmetry to write their sum of weights as A_i+A_j where A_l=binom(2s+1,l), i,j>=0 and i+j=m−b<=s−1.

For all i+j<=s−1,
```
A_i+A_j <= A_0+A_(i+j) <= A_s.
```
Here is a direct proof of the first inequality, avoiding a false global convexity assumption about binomial coefficients. Let D_l=A_(l+1)−A_l=2(s−l)A_l/(l+1). For 0<=u<=v and u+v<=s−2,
```
D_v/D_u = ((s−v)(u+1))/((s−u)(v+1))
          product_(a=u+1)^v (2s+2−a)/a
        >= ((s−v)(v+2))/((s−u)(u+2)) >=1.
```
The first comparison uses 2s+2−a>=a+2 for a<=s, and the final difference is (v−u)(s−2−u−v)>=0. Thus at fixed n=i+j<=s−1, moving from the balanced split toward an extreme cannot decrease A_i+A_j: the increment is D_(n−i)−D_(i−1)>=0. The second inequality follows since A_(s−1)+1<=A_s (strict binomial increase gives an integer gap at least one). Therefore A_b(m)=C_m throughout m<=2b−3.

Combined with the all-r anti-trace bound, **max F=C_m^r at every r whenever m<=2b−3**.

For r>=2 and odd m>=2b−1, choose k0=s+1,k1=s, all other k_i central. The distinct vector k0'=s+1−b>=0, k1'=s+1<=m and remaining entries unchanged gives the same integer weighted sum. Its positive weight is extra beyond C_m^r. Hence for ALL odd m>=2b−1 the central product is strictly exceeded at every r>=2.

For r=1 the modulus is b+1, so the preceding binomial residue argument applies directly up to m<=2(b+1)−3=2b−1. At m>=2b+1 a central k=s+1 and k−(b+1)>=0 give a strict increase. Thus r=1 has its own exact later threshold.

### Decimal consequence

For m<=17 the central product holds for arbitrary number r of decimal lanes, extending the earlier scans r<=3. At m=19 strict extra carry is forced for every r>=2; the one-lane family waits until m=21. Above the threshold the upper bound A_10(m)^r still holds, e.g. at m19 it is 92379^r versus central 92378^r. No approximant to pi or Fermat cutoff follows merely from this exact carry threshold.

## Three archive mechanisms
- [Pollock Ferrers sentinel min-kernel determinant](https://github.com/eliottcassidy2000/math/blob/main/research/pollock-sentinel-cycle-polynomial-positive-min-kernel.md): monotone nested structures produce positive Gram quantities and log-concavity; here TP2 is used on actual digit carry transitions.
- [Monotone fourth-deadline rank tails](https://github.com/eliottcassidy2000/math/blob/main/research/monotone-frontier-fourth-deadline-arbitrary-slices.md): a monotone coupling compares a whole state evolution only with its named initial condition retained. The anti-return bound uses simultaneous monotone coupling of every carry state, rather than independent endpoint probabilities.
- [Nim39 affine excursion clock](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/nim39_fraction_dynamics_20261210/AFFINE-EXCURSIONS.md): distinguish physical elapsed time and embedded return. The reflected carry boundary here is exactly the actual residue closure, rather than the ordinary transfer trace.

These are exact residue-fiber theorems, not unrestricted digit-frequency results.
