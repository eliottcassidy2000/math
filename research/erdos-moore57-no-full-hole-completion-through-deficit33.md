# Moore-57 no-full-hole stability through deficit 33
2026-12-22. Extends the independently verified r30/31 no-full-hole compiler of Shannon, Hardy, Hadamard and Euler by two conditional rungs. **Theorem:** under maximum degree 57, for a simple girth≥5 graph on 3250 vertices with total degree deficit T≤66 and at least 57 deficient vertices, absence of full-full distance>2 holes forces unique completion to a Moore graph by edge addition. Includes one possible zero incidence row. The concentrated k<57 case is covered separately by [Neményi's stronger theorem](https://github.com/eliottcassidy2000/math/blob/b375d9fc85b7bda7b15fd336eb0153c09c12903c/research/nemenyi-moore-concentrated-deficit-all-prime-rank-and-monotone-completion-through-q-minus-two.md). No maximum-degree assertion at r32/33 and no full-hole exclusion.

## 1. Sharper support cutoff via pairs of zero coordinates
Let q=57, D the k lows, R the full vertices, δ=q−deg, T=sum δ≤66, B=A[D,R]. There is at most one zero row in B, since any two such lows would have degrees at least q−(T−k+1)≥47 all within at most 66 lows, necessarily sharing more than one neighbor. Keep B₀ the nonzero rows.

Consider a nonzero dependency in an odd field or over Q, or a nonintegral rational residue vector r modulo Z with B₀ᵀr=0 in Q/Z. Extend by zero on a zero row. Its support S has s≥2 (nonzero rows), z=k−s outside lows. At any i∈S each full neighbor contains another S-row. Distinct support partners cannot pay twice, nor also be directly adjacent to i. Thus
 d_{D\S}(i)≥z−e_i, e_i=k−1−deg(i)≤T−57=:E.
Two support rows imply z≤2E+1 by their common-neighbor budget. The ordinary unit-deficit support subset O has o≥2k−T−z (at most T−k special lows). Each ordinary row has e=k−57 and at least max(0,z−e) outside-low neighbors. Count PAIRS of these neighbors across the ordinary support rows. Each pair of outside lows can occur at most once (no square). Therefore
 (2k−T−z)·max(0,z−e)·max(0,z−e−1)≤z(z−1).
This is stronger than the three-row union bound at the high end. In the entire range 57≤k≤T≤66, it bounds s≥55, including T=k=66 where z≤11. All exact scalar tests used below are included at the end.

## 2. Giant pair graph, using both sides of a cut
Make the pair-port graph P on S: an edge means a common full neighbor with EXACTLY two supported owners. If a low has unused partners u_i, and a full neighbor has t supported owners, then
 u_i+Σ_{full neighboring ports}(t−2)=s−1−d_S(i)−d_R(i)≤e_i.
Thus except at most 2e_i partners, every partner is either directly low-adjacent or a P-neighbor. On the ordinary subset O the bad count is ≤2e.

Suppose P[O] splits into unions of components of sizes a,b≥2. Since across the cut there are no pair edges, every row on a-side has ≥max(0,b−2e) ordinary low neighbors on b-side and conversely. If b>4e+1 then any two a vertices share two b neighbors, impossible. More generally, denoting t=max(0,b−2e),u=max(0,a−2e), no square implies a·t(t−1)≤b(b−1) and b·u(u−1)≤a(a−1). These two *crossed* quadratic tests exclude every scalar cut with 2≤a≤b and o=a+b≥2k−T−z_max, in the specified range (verifier below). Thus P[O] has one component of size at least o−1.

It is nonbipartite: a larger color shore of that component, of size l≥ceil((o−1)/2), would induce a low graph of minimum degree ≥max(0,l−1−2e), because same-color pairs lack P-edges. The radius-two Moore count l≥1+max(0,l−1−2e)^2 is impossible for all parameters tested below. Therefore the giant contains an odd cycle. On every P-edge the two supported coefficients are opposites. In characteristic not two, that odd cycle contradicts a nonzero field relation. Over Q/Z it forces residue 1/2 on the whole giant.

Any support vertex outside the giant either has a P-edge into it (hence residue 1/2), or has at least |giant|−2E ordinary low neighbors inside it. Two such outsiders share more than one low neighbor, since |giant|−4E>1 throughout the scalar range. Thus at most one outside label lacks a pair connection to the giant. Its row is nonzero, so some full-column equation expresses its residue as the negative sum of already-half residues: 0 or 1/2, hence 1/2 by support. This proves every fractional residue is half-integral. Any two distinct nonzero binary kernel vectors would have XOR support at most 2 z_max <k−z_max, contradictory. Consequently B₀ has full rational rank and only a possible single Smith factor 2. This strengthens the no-hole Smith theorem through r33 without a mod-four Ramsey estimate.

## 3. Silent-row gluing by conservation, independent convergence with Shannon and Hardy
Assume H[R,R]=0, with H the missing-pair mask. Write C=H[D,R]. From [A,H] at full/full pairs BᵀC=CᵀB. If B has no zero row, full row rank gives C=XB for unique symmetric rational X; the full H row sum gives X1=δ_D.

If i is a zero row, put J=D−{i}, B₀=B[J,R], C₀=C[J,R]. Full/full commutation gives C₀=R₀B₀, R₀ symmetric. **Do not discard the missing row when reading the full H sum.** It gives
 C[i,R]ᵀ=B₀ᵀ(δ_J−R₀1).
Set v=δ_J−R₀1, extend R₀ by the symmetric off-diagonal column v and choose X_ii=δ_i−1ᵀv. Then C=XB and X1=δ on the entire low shore, including the silent row.

Add X on the low block, obtaining real symmetric rational A' with row sums q. K'=J_all+(q−1)I−A'−A'^2 is supported on D×D by the exact Moore defect identity and C=XB. Regularity gives [A',K']=0 and K'1=0. The D,R block implies K'[D,D]B=0. Full rank of B₀ and symmetry give K'=0, even with a zero row (then only its diagonal could remain, killed by row sum). Thus A' satisfies the exact Moore identity.

## 4. Integral and monotone edge addition
The Smith result makes every nonzero-row coordinate of any repair row half-integral; the zero coordinate is half-integral by integer row sum. If X is not integral, any affected row has at least one fractional coordinate in B₀ (not only the silent coordinate, because row sums are integral). Its fractional support therefore has at least s_min≥55 entries. Symmetry means at least s_min affected rows, hence at least s_min² half-integral entries of Z=A'[D,D]. A diagonal term z²+z≥−1/4; each fractional offdiag square≥1/4. Summing gives energy at least (s_min²−2k)/4.
On the other hand the exact Moore identity on the repaired diagonal and fixed B gives
 Σ_{ij} Z_ij²+tr Z=Σ_i d_D(i)+T≤k√(k−1)+T.
The strict gap holds over the entire parameter bank (worst margin >125 at k=T=66). Thus X integral. The diagonal identity and row sum give each row
 Z_ii²+Σ_{j≠i} Z_ij(Z_ij−1)=0.
Every term nonnegative for integers, so Z binary with zero diagonal.

For monotonicity let X_ij=−1 denote a deleted old edge. For row i, its negative neighbors set N_i contains j, positive P_i has size |N_i|+δ_i. Each full neighbor of j needs a distinct P_i neighbor covering it because C_ij (full-site row) is nonnegative; that neighbor cannot already be low-adjacent to j by triangle exclusion. Thus d_R(j)+d_{P_i}(j)≤|P_i|. Subtracting zero coordinates gives min degree at least |N_i|−1−E in G[N_i]. Radius-two counting bounds |N_i|≤13 for E≤9. Each negative endpoint has d_R(j)≤δ_i+13, vice versa. Hence
 d_D(i)+d_D(j)≥114−2(δ_i+δ_j)−26≥114−2(T−k+2)−26>k
 for the parameter range. But i,j are adjacent in the old low graph, forbidden by triangle-freeness. No deletions, including if one row is silent. Uniqueness follows from the rank of B₀ and stipulated row sums.

A posteriori the zero-row case cannot arise at these deficits: if a low with no full neighbor has ≥47 old low neighbors, they are independent in the completed triangle-free graph and all need added edges, no one added edge can serve two. There are r≤33 added edges. This last fact is unnecessary for the repair construction.

## 5. Self-contained integer parameter verifier
All loop variables integers. The energy check squares the strictly positive difference, so no floating-point assumption.
```js
let cases=0;
for(let T=58;T<=66;T+=2)for(let k=57;k<=T;k++){
 let e=k-57,E=T-57,zMax=-1;
 for(let z=0;z<=2*E+1;z++){
  let o=2*k-T-z,t=Math.max(0,z-e);
  if(o*t*(t-1)<=z*(z-1))zMax=z;
 }
 let o0=2*k-T-zMax, s=k-zMax;
 if(o0-1-4*E<=1||s<55||2*zMax>=s)throw Error('outside/support');
 for(let o=o0;o<=k;o++){
  for(let a=2;2*a<=o;a++){
   let b=o-a,t=Math.max(0,b-2*e),u=Math.max(0,a-2*e);
   if(b-4*e<=1 && a*t*(t-1)<=b*(b-1) && b*u*(u-1)<=a*(a-1))
    throw Error('component cut');
  }
  for(let l=Math.ceil((o-1)/2);l<=o;l++){
   let d=Math.max(0,l-1-2*e);
   if(l>=1+d*d)throw Error('bipartite giant');
  }
 }
 let A=s*s-2*k-4*T;
 if(A<=0||A*A<=16*k*k*(k-1))throw Error('energy');
 let n=0;
 for(let j=1;j<=k;j++)if(j>=1+Math.max(0,j-1-E)**2)n=j;
 if(114-2*(T-k+2)-2*n<=k)throw Error('negative');
 cases++;
}
console.log(cases); // 30 parameter pairs
```
The script prints 30. The proof of rank, integrality and graph completion uses only these scalar necessary conditions and exact identities, not a sample of graphs.

## Three historical recombinations
- [August coordinate-boundary rational-fibre place budget THM-3983](https://github.com/eliottcassidy2000/math/commit/7245abe4ba932664882c92a88df31c4211eee948): a missing boundary coordinate must be paid by actual places, here the missing incidence coordinate is restored by the full-column conservation law.
- [July coprime-lens lattice stratification](https://github.com/eliottcassidy2000/math/commit/f18a751d054d177d5084dd64f88c77fc11f89e76): separate the ordinary unit-deficit support before charging the exceptional rows, rather than using the largest deficit on every row.
- [July AMM 12592 integrality closes the six-period residual](https://github.com/eliottcassidy2000/math/commit/fdb7df0962b66b8e49abaa590460b05080bde618): isolate the actual half-integral residue left by an odd-cycle relation and compare it with the integral target. Here the extra diagonal energy is the decisive veto.

This compiler reaches conditional r33, but only for graphs with no actual full-full holes. The currently unconditional degree cap through31 does not itself supply no-hole geometry.
