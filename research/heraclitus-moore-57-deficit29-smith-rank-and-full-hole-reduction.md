# Degree 57 deficit 29: complete low-incidence Smith reduction
2026-12-22. New exact near-Moore reduction, NOT an unrestricted existence proof. At the half-degree frontier the next edge deficit is 29. Kaczynski's current [degree cap through 31](https://github.com/eliottcassidy2000/math/commit/8cae951ddc911ef9ebe3f6eb4f40299a073bb06c) allows us to assume cap 57 at deficit 29, but we state the argument under that cap. Extends the private-port commutator of [Gauss](https://github.com/eliottcassidy2000/math/commit/47f7f2869a38d99cfd00117050d01eedf135812a) and Riemann's k<=56 completion, beyond the private-column range.

**Theorem.** Let G have 3250 vertices, girth at least five, maximum degree q=57, total degree deficit T<=58. Let D be deficient vertices, k=|D|, R the remaining ones, B=A[D,R]. Then:
1. B has full row rank over Q, and the only possible nonunit Smith invariant is a single 2.
2. If B has a nontrivial binary left kernel, there is no full-full distance>2 pair.
3. If there is no full-full distance>2 pair, G completes uniquely to a Moore graph, even when B has no private columns.
Consequently a noncompletable deficit-29 graph must have k>=57, B surjective as an integral map, and a full-full hole. This leaves a precise obstruction for Euler's long path constraint. Existence of such a graph is open.

## 1. Low-neighborhood budget
Write delta_i=q-deg(i), T=sum delta_i, e_i=k-1-deg(i)=k-1-q+delta_i<=T-q<=1.
Let H be the distance>2 indicator on distinct pairs. The exact girth-five identity is
 A²+A=J+(q-1)I-diag(delta)-H,
 H·1=q delta+A delta,
 [A,H]_{ij}=(delta_j-delta_i)(1-A_ij).
All rows of H outside the union of low closed stars vanish. For a low i let f_i be its full-neighbor count and c_i=k-1-d_D(i)=e_i+f_i the number of other lows outside its closed star. Any full vertex missed by i has a low neighbor, but not i or a low adjacent to i. Hence
 q delta_i + sum_{low neighbors j}delta_j - c_i <= sum_{low j outside closed star i}(q-delta_j).
Adding gives (q-1)delta_i+T <= (q+1)c_i.
In particular f_i>0: if f_i=0, c_i=e_i<=1, and e_i>=0 implies T>=q; (q-1)+q>q+1.
For each i, two distinct other low vertices cannot use the same pair twice: their adjacency or shared full neighbor counts at most once by girth five.

## 2. Characteristic-zero rank
Suppose a nonzero real left relation on B has positive set P, negative set N, zeros Z. Both signs occur because every row has at least one 1. For positive i, every full neighbor has a negative low neighbor, consuming a distinct member of N not adjacent directly to i. Thus deg(i)<=|N|+d_{P∪Z}(i); in particular d_P(i)>=|P|-1-e_i>=|P|-2 and d_Z(i)>=|Z|-1. Analogously for N.
If |P|>=4, girth-five minimum-degree counting gives |P|>=1+(|P|-2)^2>|P|, impossible. Likewise |N|<=3. Every nonzero row lacks a private full neighbor, so deg(i)<=k-1. At least two such vertices imply T>=2(q-k+1)+(k-2)=2q-k, whence k>=56. Thus |Z|>=50. Any two support vertices have at least |Z|-2 common zero neighbors, contradiction. B has full row rank.

## 3. Integral saturation: all surviving fractional residues equal 1/2
Let r in Q^k have B^T r integral and let S be its noninteger coordinates, Z=D\S. If S nonempty, every full neighbor of any S vertex contains another S vertex, hence |S|>=2 and k>=56 as above. Counting distinct support partners gives deg(i)<=|S|-1+d_Z(i), so d_Z(i)>=|Z|-e_i>=|Z|-1. Two support vertices can share at most one zero neighbor; consequently z=|Z|<=3 and s=|S|>=k-3>=53.

For each support i, at a full neighbor x put m_x=|N(x)∩S|>=2. Distinct pairs give
 d_S(i)+sum_{x full neighbor i}(m_x-1)<=s-1,
 so sum(m_x-2)<=s-1-deg(i)+d_Z(i)<=e_i<=1.
In particular there can be at most one triple column at i and no column of size >=4. Define the pair graph on S by edges from full columns with exactly two support entries. For each i, among nonneighbors of i in this graph, all but at most two are adjacent to i inside G[D]: unused pair budget plus two entries for any triple column never exceeds two.

The pair graph has one component containing all but at most one vertex. Indeed any partition of its components into U,V with |U|>=2,|V|>=6 would give two U vertices >=|V|-4 common G-neighbors in V, impossible. Since s>=53, such a partition exists unless one component has size s or s-1 (if all components small, collect at least two vertices while leaving six). The big component is not bipartite: a bipartition has a shore of size >=26; any two vertices there have >=26-2-4 common G-neighbors within it, impossible.
Along every pair edge r_i+r_j=0 modulo Z, so an odd cycle forces r_i=1/2 modulo Z throughout the big component. Any isolated vertex has a full neighbor and that column must be a triple (otherwise a pair edge), meeting the two half-residues, forcing the isolated residue integral, contradiction. Thus all s noninteger residues are half-integers. This proves the exponent of the lattice cokernel of B divides 2. Its 2-rank is at most one: two different nonzero binary left-kernel vectors have supports missing <=3 positions each, so their difference has support <=6, contrary to the same >=53 bound. Therefore the Smith factors are all 1, possibly one 2.

## 4. Binary nullity already removes every full-full hole
If 1_S is a nonzero binary left relation, each full column has either zero or two S entries (even, and a column >=4 contradicts the overhead bound from section 3). Also z<=3.
Suppose x is a full vertex incident to a full-full hole. By Gauss's commutator, **every** one of its q neighbors lies in the union of all low closed stars; otherwise a clean full neighbor would annihilate any such hole. Each low closed star meets N(x) at most once. The z outside-S lows account for at most z of these q ports, so at least q-z ports meet S. A full port meeting S has exactly two S incidences; a low port meeting S at least one. x itself has at most 2+z low neighbors. Thus the incidences of S closed stars with N(x) are at least
 2(q-z)-(2+z)=2q-3z-2>=103,
 but there are s<=58 such stars, each contributing at most one. Contradiction. Therefore any full-full hole forces integral surjectivity of B (all Smith factors 1).

## 5. Even fractional repair cannot survive the no-hole hypothesis
Assume H[R,R]=0. Denote L=A[D,D], F=A[R,R], C=H[D,R], M=H[D,D].
The full-full commutator says B^T C=C^T B. If Bv=0 then B^T Cv=0, so Cv=0 by full row rank. Hence C=XB for a unique rational matrix X, and the same identity makes X symmetric. Row sums give X1=delta_D because C^T1=B^T delta_D. As in Gauss, the original full-low identity gives F B^T=J-B^T(X+L+I), while the full-low commutator gives
 B^T M+F B^T X-B^T X L=J diag(delta_D)-B^T diag(delta_D).
Substituting and canceling the injective B^T yields
 M=X+LX+XL+X²-diag(delta_D).
Thus A'=A+diag(X,0) is rational symmetric, A'1=q1 and A'^2+A'=J+(q-1)I.

We prove X integral, instead of silently equating a rational repair with edges. Each fractional row of X satisfies B^T r integral, so section 3 forces at least k-3 entries half-integral and k>=56. Symmetry forces at least k-3 fractional rows, so the low block U=L+X has at least (k-3)^2 half-integral entries, of which at least (k-3)^2-k are off diagonal. For a diagonal real value t, t²+t>=-1/4. Consequently, if any fractional entry occurs,
 sum_ij U_ij²+tr U >= ((k-3)^2-2k)/4 >= 674.25 (k>=56).
But the diagonal of the exact rational Moore identity gives this energy exactly sum_i d_D(i)+T. In the induced girth-five graph D, radius-two counting gives sum d_D(i)^2<=k(k-1). Cauchy-Schwarz bounds the energy by k sqrt(k-1)+T<=58 sqrt(57)+58<500. Contradiction. Therefore X is integral.

Finally each row of U has sum d_D(i)+delta_i, and sum of its squares plus U_ii is the same by the diagonal identity. Subtract:
 U_ii²+sum_{j!=i} U_ij(U_ij-1)=0.
Every summand is nonnegative for integer entries. Thus U is a simple 0/1 zero-diagonal adjacency. It remains to show no old low-low edge was removed: if L_ij=1 but U_ij=0, there are original length-one-or-two paths between i and its full neighbors x, but one may be changed. Instead use Euclid's distance argument directly on an attempted remove: for each removed old low edge ij, all full neighbors x of j previously at distance two from i must still have a unique path to i in A'. Since j may share x with another low h, X_ih can compensate. Section 3 does not itself ensure monotonicity. We now supply the needed monotonicity separately.

If X_ij=-1, then for every full neighbor x of j the nonnegative C_ix=(XB)_ix requires a positive X_ih=1 at some other low neighbor h of x. Also an old low neighbor h of j cannot share a full neighbor x with j. Let P_i={h:X_ih=1} and N_i={h:X_ih=-1}; all other X entries zero. Row sum |P_i|-|N_i|=delta_i. For j in N_i, distinct full-neighbor witnesses give deg(j)<=|P_i|+d_{D\P_i}(j). In particular d_{N_i}(j)>=|N_i|-1-e_j>=|N_i|-2, so |N_i|<=3. As delta_i could be large, use a sharper fact: X_ij=-1 implies i,j adjacent in original G, and each has at least q-k+1 deficit (no private full neighbor at either negative endpoint). At k>=56 and T<=58, delta_i<=T-(k-1)<=3. Thus |P_i|<=6. The inequality above forces j to have at least k-1-|P_i|-e_j>=k-8 neighbors outside P_i. Apply to the symmetric negative endpoint i as well, using |P_j|<=6, giving d_D(i),d_D(j)>=k-8. Since i,j are adjacent, their low neighbor sets excluding each other are disjoint (triangle-free), so d_D(i)+d_D(j)<=k. But 2(k-8)>k for k>=56. Contradiction. Every X_ij>=0. There is no diagonal or added multiplicity since U is 0/1. This completes G by exactly T/2 newly added edges. Uniqueness follows from B's full row rank and C=XB.

For clarity, the negative endpoint argument uses X_ij=-1 => every full neighbor of j must have another low neighbor, so no private full neighbor at j, and symmetry gives the same at i; T>=2(q-k+1)+(k-2)=2q-k gives k>=56. The sign bound uses d_{N_i}(j)>=|N_i|-1-e_j from subtracting all zero coordinates, without assuming X row itself is a relation.

All noncompletion is now concentrated on actual full-full holes. No claim that such holes are impossible, nor that degree 57 exists.

## Three archive splices and peer transfers
- [July map-graph staircase vertex-star cut/cycle split](https://github.com/eliottcassidy2000/math/commit/f8b5054061a30ecf1292a13b7133dbb025dd0dc6): binary incidence has conserved cycle parities. The present support pair graph is unsigned over integers; an odd cycle preserves a 2-torsion residue rather than a free signed mode.
- [July AMM 12592 centered block-profile solver](https://github.com/eliottcassidy2000/math/commit/2310613d467496ff1f587fafea097af72e0830c1): exact half-integral center can satisfy modular tests but violate an archimedean envelope. The low-block square energy is our literal analogue, and rules out the half-integral repair.
- [October Gold Pell integral half-step and mod-11 carrier](https://github.com/eliottcassidy2000/math/commit/547abbaf83305360cabb922ccc857e4ae3045ed6): formal half-step can leave the positive admissible chamber. This is why the last monotonicity test is separate from proving the integer Moore identity.
- Euler's path-count obstruction to full-full holes now applies to the only remaining degree-57 r=29 obstruction; Riemann's k<=56 case plus Kaczynski's cap and Euclid's uniqueness bound complement it. Need prove no full-full hole without assuming private columns or use it to rule out the remaining near-graphs.
