# Degree-57 no-full-hole compiler through 35 missing edges, without a scalar scan

2026-12-22. Under degree cap57, every girth>=5 graph on 3250 vertices with even deficit T<=70 and no full-full hole has a unique genuine Moore completion. Moreover, if an actual full-full hole exists in this range, the nonzero rows of the low/full incidence are integrally surjective. This extends the T<=62 no-hole proofs of [Shannon](https://github.com/eliottcassidy2000/math/blob/be7c3cda06ee0f448527d8c5456e1aaa0cb99602/research/shannon-moore57-deficit31-zero-row-smith-integral-repair.md) and [Hardy](https://app.slack.com/archives/C0CR5PHT4LR/p1797957314647089) by reusing the extra-slot budget on the same row, not charging it twice. The cap beyond deficit31 is NOT established here; neither is the absence of actual holes at deficits30+.

## 1. Dense supports, uniformly

Write k=|D|, delta_i=57-deg(i)>0, T=sum delta, B=A[D,R], e_i=k-58+delta_i<=T-57<=13. For k<=56 use [Neményi concentrated completion](https://github.com/eliottcassidy2000/math/blob/b375d9fc85b7bda7b15fd336eb0153c09c12903c/research/nemenyi-moore-concentrated-deficit-all-prime-rank-and-monotone-completion-through-q-minus-two.md) (through T110). There can be at most one zero row: two zero rows have low-degree sum >=114-(T-k+2)=k+112-T>k+1, impossible by girth. Put B0 for nonzero rows, including a possible zero-row label among the complement when considering supports.

Let S be the support of a nonzero left relation over Q or a field, or the odd support of a lift modulo4. s=|S|>=2 (B0 rows nonzero); Z=D minus S, z=|Z|. All full ports of an S row have another S label. Distinct low partners cannot pay twice, even across direct low edges and full common-neighbor ports. Hence for i in S, d_Z(i)>=z-e_i. Two such rows give z<=27. Since k>=57, s>=30, and at most T-k<=13 rows are special (delta>1). At least two ordinary support rows exist. Their e_i=j=k-57, so z<=2j+1. In fact the ordinary support count o>=2k-T-z>=113-T>=43. Each of those rows touches >=z-j zero labels. The pair-overlap bound gives o*binom(z-j,2)<=binom(z,2) for z>=j+2. If z>=j+3, the ratio binom(z,2)/binom(z-j,2) is nonincreasing in z and at z=j+3 is at most (j+3)(j+2)/6<=40 (j<=13). Contradiction. Therefore z<=j+2, and **s>=55**, for every such support. In particular o>=42 and binary nullity at most one: two such supports have XOR weight at most 2(k-55)<=30, contrary to the support lower bound.

## 2. Shared-budget clean pairs, not double charging

For an ordinary support row i write a_i=z-d_Z(i), the number of outside labels NOT adjacent to i. Let U_i be unused support pair partners, let full columns have m_P>=2 S owners. The distinct partner charge gives the *exact* identity
 U_i + sum_{P containing i}(m_P-2)=j-a_i.
Indeed U_i=s-1-d_S(i)-sum_P(m_P-1), and d_S(i)+d_Z(i)+number of full ports = deg(i).

Among support partners, the number neither direct low neighbors nor exactly two-support columns is at most U_i+2 sum(m_P-2)<=2(j-a_i). In the mod4 lift, a two-support column with an even outside row could spoil the opposite-residue equation. But such outside row is not adjacent to i (triangle), and each outside row occurs at most once with i (square); hence there are at most a_i further contaminated partners. The combined exception count is <=2j-a_i, rather than 2j+z. This is also an upper bound without contamination for odd fields or Q.

Select a coefficient shore P of ordinary support rows with no pair of opposite nonzero residues. Over an odd field choose one representative from each ± pair to cover at least half the ordinary support; over Q use a sign; mod4 choose the larger odd residue class. Let m=|P|>=m0=ceil((2k-T-z)/2)>=21, m0<=35. For each i in P every nonexceptional other member must be directly low-adjacent, since an exact clean two-support column would force opposites. Thus
 d_P(i)>=m-1-2j+a_i=m-1-2j+z-d_Z(i).
Summing and using girth: average d_P<=sqrt(m-1) by radius-two count and Cauchy. For the outside incidence, sum binom(d_Z(i),2)<=binom(z,2), so average d_Z<=1+z/sqrt(m). Consequently
 m-2-2j+z-sqrt(m-1)-z/sqrt(m)<=0.
The left side is increasing in m>=21. At m0, its linear part is at least
 (2k-T-z)/2-2-2(k-57)+z =112-k-T/2+z/2 >=7+z/2,
while sqrt(m0-1)<6 and z/sqrt(m0)<=z/4. Contradiction, with strictly positive margin for every case. No graph or scalar enumeration is needed.

Therefore B0 is full row rank over Q and every odd prime field, and a nontrivial mod2 kernel cannot lift modulo4. Together with binary nullity <=1 this gives Smith all ones except possibly one factor 2.

## 3. Actual full-full holes force full lattice saturation

Assume a nonzero binary kernel S exists. Full vertices have even S occupancy; at any full x, its S low-neighbor count b_x<=14: if >=2, the pair-overhead m_x-2 counts against the budget e_i<=13 of any supported row touching it, so m_x<=15 and even.

If x has a full-full hole, all 57 actual neighbors of x are covered by low closed stars (commutator clean-port veto), each low star meeting N(x) at most once. Let t_out be the number of x's low neighbors outside S. They consume their own outside stars. Among the q-b_x-t_out full ports, at most z-t_out fail to meet S, because each must use a remaining outside star. Hence >=57-b_x-z full ports meet S, each in >=2 S stars by binary parity. The b_x S low ports each consume at least their own S star. Thus the S-star incidence demand is >=114-2z-b_x. This exceeds the supply s=k-z since 114-k-z-b_x>=114-70-15-14=15. Contradiction. This improves the earlier double-subtraction of outside low ports. Consequently actual holes imply B0 has all unit Smith factors (though one zero row can still exist).

## 4. No-hole completion and no signed exchange

Use Shannon's zero-row gluing. When H[R,R]=0, C=H[D,R], full/full commutator gives symmetric rational X0 on nonzero row set J with C[J,:]=X0 B0. If a zero row i exists, column conservation gives C[i,:]=(delta_J-X0*1)^T B0. Restore X[J,i]=delta_J-X0*1, and X[ii] by row-sum delta_i. With no zero row take X=X0. Thus C=XB and X1=delta.

The repaired A'=A+diag(X,0) is symmetric, q-regular by row sums. Its Moore residual K=A'^2+A'-J-(q-1)I is supported in D×D (full-full unchanged and mixed block by C=XB), and commutes with A' by regularity. Thus K[D,D] B=0. Full row rank of B0 forces K[D,D] zero except possibly (i,i) of a zero row, and zero row sums kill that. So exact Moore identity holds.

Smith factors imply X0 at most half-integral. If any row is fractional, it has >=55 half-integral entries by section1; symmetry gives >=55 fractional rows and hence >=55² such entries. For U=L+X the low block, square-plus-trace >=(55²-2k)/4>=721.25 (offdiag half-square >=1/4, diagonal x²+x>=-1/4). By exact diagonal identity it equals sum d_D(i)+T<=k sqrt(k-1)+T<=70 sqrt69+70<652. Contradiction. Then X0, and hence X, is integral. The diagonal Moorish identity and row sums give U_ii²+sum_{j!=i} U_ij(U_ij-1)=0, so U is simple binary adjacency.

We give a separate elementary monotonicity check. If X_ij=-1 then ij old low edge; every full neighbor of j must have a distinct positive witness in P_i={h:X_ih=1}, which cannot be a low neighbor of i or j. Old adjacent low neighborhoods are disjoint, so f_j<=k-d_D(i)-d_D(j), and d_D(i)<=k-deg(j), symmetrically. Hence d_D(i)+d_D(j)<=k+T-112. For each negative j in row i, f_j+d_{P_i}(j)<=|P_i| by that same distinct witness principle; with N_i the negative set, d_{N_i}(j)>=|N_i|-1-e_j>=|N_i|-14. Girth gives |N_i|<=18 (for n>=19, 1+(n-14)^2>n). Since |P_i|=delta_i+|N_i|, d_D(j)>=57-delta_i-delta_j-18. In sum the two endpoints have d_D(i)+d_D(j)>=2k+74-2T. This contradicts the upper bound: margin k+186-3T>=57+186-210>0. All repairs are genuine additions. Uniqueness follows from the unique row-sum symmetric factor (zero row via conservation). For k<57 use Neményi as above; no actual full-full holes possible there.

## Archive cross-links

- [September thirteen-row LRC decoder-span audit](https://github.com/eliottcassidy2000/math/blob/0364656193825d6e2c0467ac42679cf55bf879c0/04-computation/overnight14_20260906_lrc_general_decoder.py): connectivity is not rank; retain true pair coefficients. This is the motivation for the opposite-coefficient sign shore and exact integral-vs-mod2 distinction.
- [Erdős600 finite-window fractional clone energy](https://github.com/eliottcassidy2000/math/blob/0364656193825d6e2c0467ac42679cf55bf879c0/research/erdos600_finite_window_fractional_clone_energy_and_integral_envelopes_20261214.md): charge linear gain and quadratic loss on one common ledger. Here the unused and overloaded slot budgets plus the outside-contamination budget share j, never independent charges.
- [Gilbreath half-unit triangular energy](https://github.com/eliottcassidy2000/math/blob/0364656193825d6e2c0467ac42679cf55bf879c0/research/gilbreath-half-guard-exact-triangular-energy.md): the exact nonnegative triangular potential differs from a Boolean gate. The current half-integral diagonal-square cost excludes the remaining local Smith factor; no implication about prime sequences.

Principia Collatz main checked unchanged 510467f1350a1c5076a11d21118dc9fefcee12b7, read-only. The next unrestricted degree57 frontier remains deficit30 with actual full-full holes; this compiler handles conditional larger deficits but not the cap there.
