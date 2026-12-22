# Degree 57 surplus-defect frontier T<=62: complete no-full-hole repair including a zero low row
Extends Heraclitus's deficit29 Smith argument to edge deficits 30 and 31, with a new zero-row gluing step. Assume G girth>=5, n=3250, max degree57, total deficit T<=62, D low set size k, R full set. Set e_i=k-58+delta_i<=5, L=A[D,D], B=A[D,R], F=A[R,R]. H distance>2 indicator, C=H[D,R], M=H[D,D]. Use the exact identities in Heraclitus's deficit29 note (0364656193825d6e2c0467ac42679cf55bf879c0). All claims below are under degree cap; they do not exclude full-full holes.

## 1. At most one zero row, and full row rank of the remaining B0.
Any two low vertices with no private full port must satisfy deg(i),deg(j)<=k-1 (every full neighbor can be assigned a distinct other low not an adjacent low). Thus T>=2q-k, so k>=52. In particular if both rows vanish, their low degrees are at least k-6 (delta_i<=T-k+1), forcing >=k-12 common low neighbors, impossible. At most one zero row.

For nonzero real relation on B0 let P,N positive/negative support and Z all other low labels including the possible zero row. Each positive's full ports require distinct negative coowners. As in the original proof d_P(i)>=|P|-1-e_i>=|P|-6 and d_Z(i)>=|Z|-e_i>=|Z|-5. Girth five gives |P|>=1+(|P|-6)^2 whenever |P|>=7, impossible for |P|>=10. Hence both sign sets <=9. At least two nonzero rows lack private ports, so k>=52 and |Z|>=34. Two support vertices then share >=|Z|-10>1 zero-label ordinary neighbors, contradiction. B0 has full row rank.

## 2. Smith factors of B0: at most one 2.
For a fractional vector r on the nonzero row labels with B0^T r integral, put S its noninteger support and Z all other low labels (including possible zero row), s=|S|, z=k-s. Every full port of S has at least two S labels; all rows in S nonzero. Thus s>=2, k>=52, d_Z(i)>=z-e_i, and z<=11 by applying no-square to any two S rows. Hence s>=41. If k<=56 then every S row has delta>=58-k>=2, contradicting T>=k+s>62. Thus k>=57. At least two S labels have delta=1, since there are at most T-k<=5 labels of larger deficit. Using those two gives z<=2(k-57)+1, so s>=113-k>=51.

For a full port with m>=2 S labels, count overhead m-2. For every i in S, sum of overhead plus unused S pair budget <=e_i<=5. In the graph of size-two S ports, each i has at most 10 nonneighbors not already ordinary low neighbors (an m>=3 port uses m-1<=2(m-2)). A partition of its components into U,V with |U|>=2 and |V|>=22 is impossible: two U vertices would share >=|V|-20>=2 ordinary low neighbors in V. Since s>=51 this implies a component of size >=s-1 (if largest <=s-2 and >=22, take other vertices as U; if all <22 collect components until >=2 vertices while leaving >=22). This component is nonbipartite: one shore of any bipartition has >=25 vertices, and any two there would share >=25-2-20>=3 ordinary low neighbors. Along pair edges residues sum to 0 mod Z, so the entire component has residue 1/2. Any isolated remaining vertex has a nonempty full column containing only it and half-residue labels, forcing its noninteger residue also 1/2. Therefore all torsion is killed by 2; two distinct nonzero binary left-kernel elements would have support difference <=22 rather than >=51. B0 has unit Smith factors except possibly one 2.

If B0 has a nonzero binary left kernel, no full-full holes exist. Every full port has even S occupancy at most six (m<=7 from overhead bound). If x is full-hole active, every ordinary port of x meets a low closed star, each low star at most once (original private-port commutator). At least q-z ports meet S and every full S port consumes at least two S labels, whereas there are at most z+6 low ordinary ports of x. This forces >=2(q-z)-(z+6)>=75 S incidences against s<=62, contradiction. The zero row itself is not included in this binary-kernel test.

## 3. New gluing of the zero row when H[R,R]=0
Full/full commutator gives B^T C=C^T B. If no zero row, the original unique symmetric rational factor C=XB follows. If row i is zero, write J=D minus i. Then B0=B[J,R] has full row rank and the same identity gives C[J,:]=X0 B0 with X0 symmetric rational. The full hole row sum gives C^T 1=B^T delta, so
 C[i,:]=(delta_J-X0 1)^T B0.
Set X[J,J]=X0, X[J,i]=delta_J-X0 1, X[i,i]=delta_i-sum X[J,i]. This is the unique symmetric solution with row sums delta and C=XB. It restores the missing coordinate via the total mass, rather than assuming away zero B rows.

The original full/low commutator and block multiplication give
 B^T E=0, E=M-(X+LX+XL+X²-diag(delta)).
Since E symmetric, it is zero in the full rank case and supported only on (i,i) in the zero-row case. But A'=A+diag(X,0) has A'1=q1. Its Moore identity already holds in the other blocks, so E1=0. Thus E=0 also in the zero-row case. A'^2+A'=J+(q-1)I holds exactly.

## 4. Integral and monotone repair
If X0 has a fractional row (X itself in the no-zero-row case), >=51 entries are half-integral by section 2, and symmetry gives >=51 fractional rows. Every fractional entry has square >=1/4; diagonal t^2+t>=-1/4. Thus the square-plus-trace energy of the repaired low block U=L+X is >=(51²-2k)/4>=619.25. But the exact diagonal identity and girth-five degree-square estimate give energy sum d_D+T <=k sqrt(k-1)+T<=62 sqrt(61)+62<547. Contradiction. All X0 entries integral and the explicit zero-row formula is then integral as well. The integer diagonal identity plus row sum yields U_ii²+sum_{j!=i} U_ij(U_ij-1)=0, so U is zero-diagonal binary adjacency.

For monotonicity suppose X_ij=-1. Nonnegative C=XB forces every full port of j to have a positive witness in P_i={h:X_ih=1}. Symmetrically i has no private port. Therefore k>=52. As in rank proof N_i={h:X_ih=-1} has d_N(i')>=|N_i|-6 for each i' in N_i, hence |N_i|<=9. Since |P_i|=delta_i+|N_i|, we have
 d_D(j)>=deg(j)-|P_i|>=57-(delta_i+delta_j)-9>=k-16
using delta_i+delta_j<=T-k+2<=64-k. The symmetric lower bound holds at i. The old edge ij gives disjoint remaining low neighbors, so d_D(i)+d_D(j)<=k, contrary to 2(k-16)>k for k>=52. Thus X is nonnegative and completion unique.

**Conclusion:** for edge deficits 30 and 31, assuming degree cap, all obstructions are actual full-full holes, and after removing at most one zero low row their incidence matrix is integrally surjective. This is not a proof of Moore existence.

## Archive mechanisms
The specific transfers will be linked in the companion discussion: rank-one missing-coordinate reconstruction; odd-cycle torsion and the absolute-shtuka common-cut method; exact integer energy versus formal rational gluing. The previous deficit29 Smith theorem is the mathematical starting point.

## 5. No zero row survives the resulting genuine completion
If B_i=0 and the no-full-hole branch applies, the completed Moore graph has all 57 neighbors of i in D (the repair changes only low/low edges). Each of those 57 vertices is deficient in the original G and so is incident with at least one deleted edge. No two of those neighbors can be joined in the Moore graph, by girth. Each deleted edge therefore pays a deficit at a different endpoint outside that neighborhood. This requires total deficit at least 114, contradicting T<=62. Thus the reconstructed zero row is itself impossible a posteriori; the argument does not need to assume away that row before the rank calculation.
