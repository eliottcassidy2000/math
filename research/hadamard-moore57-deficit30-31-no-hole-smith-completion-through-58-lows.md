# Deficit 30/31: extend the no-hole integral completion compiler through 58 lows

2026-12-22. After the collective deficit-29 closure, this advances the next two edge-deficit levels. **Theorem:** let G have 3250 vertices, girth at least five, maximum degree 57, total deficit T in {60,62}, and k≤58 deficient vertices. If no full-full hole exists then G has a unique Moore-57 completion by adding T/2 edges. In particular this holds automatically for k≤56, since a full-full hole requires ≥57 distinct low closed stars to cover its 57 ports. The degree-cap hypothesis is explicit; no assertion about the full-hole k≥57 cases or Moore existence.

This extends [Heraclitus's deficit-29 Smith repair](https://github.com/eliottcassidy2000/math/blob/0364656193825d6e2c0467ac42679cf55bf879c0/research/heraclitus-moore-57-deficit29-smith-rank-and-full-hole-reduction.md). It uses the low deficit inventory, not a numerical extrapolation of previous bounds.

## 1. Every low row is nonzero, and the sign rank survives.
Put q=57, δ_i=q-deg(i)>0 on D, e_i=k−1−deg(i)=k−58+δ_i≤T−q≤5. Write B=A[D,R] for low/full incidence, H for the indicator of pairs at distance>2. Let c_i=k−1−d_D(i). The row identity H1=qδ+Aδ gives qδ_i+Σ_{j∼i,j∈D}δ_j holes at i. At most c_i are low; every full hole has a low neighbor outside i's closed low star. Charging those full holes to these c_i low stars gives
 (q−1)δ_i+T≤(q+1)c_i.
If B row i were zero, c_i=e_i=δ_i+k−58. Then T+58(58−k)≤2δ_i. For k≤57 the LHS is ≥118 while δ_i≤57. For k=58, δ_i≤T−57≤5, again impossible.

For a nonzero real relation on the rows B, let P,N,Z be its positive, negative and zero shores. Both signs occur by the nonzero row condition. For i∈P each full neighbor must have a negative witness; all such witnesses are distinct and not ordinary neighbors of i by girth. Hence deg(i)≤|N|+d_{P∪Z}(i), giving d_P(i)≥|P|−1−e_i≥|P|−6 and d_Z(i)≥|Z|−e_i≥|Z|−5. Similarly on N. If |P|≥9 its induced minimum degree |P|−6 gives radius-two size 1+(|P|−6)^2>|P|, impossible. Hence |P|,|N|≤8. Two support vertices have no private full neighbor; each then has degree≤k−1. So T≥2(q−k+1)+(k−2)=2q−k, implying k≥52. At least 36 zero lows remain, and two support vertices share ≥36−10=26 zero neighbors, a square. Thus B has full row rank.

## 2. Every Smith factor is 1, except possibly one factor 2.

For a nonzero modular left-kernel vector write S for its support, Z=D\S. Every full neighbor of any i∈S has another S neighbor. Any pair of lows supports at most one of a direct low edge or a common full neighbor. Thus deg(i)≤|S|−1+d_Z(i), and d_Z(i)≥|Z|−e_i. Also |S|≥2 and each member lacks a private full neighbor, so as above k≥52. Two support vertices share at least |Z|−10 low neighbors, implying |Z|≤11 and |S|≥41.

If k≤56, a support member must have δ≥q−k+1≥2. There are at most T−k≤10 such special lows, contradiction. In this range there is no nonzero modular kernel for any prime, so B is integrally surjective.

Now k=57 or58. A support includes many ordinary δ=1 lows (at most T−k≤5 specials). On ordinary rows e_i=k−57≤1. Two ordinary support rows imply |Z|≤3 (indeed ≤1 at k57), hence |S|≥55.

At an ordinary support row i, every pair partner in S is either a low neighbor, or shares a full neighbor with i, except at most one unspent partner; a full column with m≥3 support owners consumes m−2 extra partner slots. The joint unspent-and-extra budget is e_i≤1. Thus outside at most two exceptional partners every pair is a low edge or a two-support column. The exception relation among ordinary support rows is symmetric. Over any odd prime field the latter good pairs force nonzero opposite coefficients; they form a bipartite graph, while low edges form a triangle-free graph. Remove the at most five special lows. On ≥50 remaining ordinary support rows the exception graph has maximum degree 2. An independent set of ≥17 gives a red/blue complete graph coloring with no monochromatic triangle, contradicting R(3,3)=6. Therefore B has full rank in all odd characteristics.

In characteristic 2 every nonzero kernel vector has support ≥55, so two distinct nonzero ones would have XOR support ≤6: impossible. Binary nullity ≤1. To exclude modulus-4 lift of a nonzero binary kernel, retain the odd-support S. A two-support column might contain a further even low; each ordinary support row has at most |Z|≤3 such contaminated columns (one per even low). Enlarge its exception set to size≤5 among ordinary support rows. An independent set of size≥9 remains from ≥50 rows. Its clean two-owner relations force opposite odd residues mod4, again bipartite, while low edges triangle-free; R(3,3)=6 rules it out. Thus no Smith factor divisible by4. Combining with rational rank and all odd primes, B has Smith factors all 1 except at most one 2.

## 3. No-hole repair is integral and binary.
Assume H[R,R]=0. Write A in blocks L,B,F and H in blocks M,C,0. The full-full commutator BᵀC=CᵀB and full row rank give symmetric rational X with C=XB. From row sums X1=δ. The low-full Moore identity gives F Bᵀ=J−Bᵀ(X+L+I), where all-ones blocks have the indicated shape. Substitution into the mixed commutator gives
 M=X+LX+XL+X²−diag(δ).
Consequently Z=L+X, A'=A+diag(X,0) obey A'1=q1 and A'^2+A'=J+(q−1)I exactly (no prior binary assumption).

The Smith bound implies entries of X half-integral at worst. A fractional row has a nonzero binary kernel of B and hence ≥55 fractional entries. Symmetry then forces ≥55 fractional rows, hence ≥55²−58 fractional off-diagonal entries (k≤58). Every diagonal satisfies t²+t≥−1/4, so
 Σ_{ij} Z_ij²+tr Z ≥ (55²−2*58)/4=727.25.
But the diagonal of the repaired Moore identity makes this quantity equal Σ_i d_D(i)+T. Girth-five low-degree square count Σ_i d_D(i)²≤k(k−1) gives upper bound k√(k−1)+T≤58√57+62<500. Contradiction. Thus integral.

Each repaired low row has Σ_j Z_ij²+Z_ii=Σ_j Z_ij. For integers this yields Z_ii²+Σ_{j≠i}Z_ij(Z_ij−1)=0, so diagonal zero and other entries 0 or1. The only remaining concern is removal of old low edges.

## 4. Monotonicity of the repair.
If X_ij=−1 then i,j adjacent in old G. From C=XB≥0 every full neighbor of either i or j has another low neighbor. Hence δ_i,δ_j≥q−k+1 and T≥2q−k, i.e. k≥52 and δ_i,δ_j≤T−k+1≤11.

For row i let N_i, P_i be its negative and positive support. Every full neighbor of any j∈N_i has a witness in P_i, distinct and not ordinary-adjacent to j by girth. As above, d_{N_i}(j)≥|N_i|−1−e_j≥|N_i|−6, so |N_i|≤8. Row sum |P_i|−|N_i|=δ_i gives |P_i|≤19. Hence d_D(j)≥deg(j)−|P_i|≥k−25. Symmetrically d_D(i)≥k−25. Adjacent lows have total induced degrees≤k by triangle-freeness, yet 2(k−25)>k for k≥52. Contradiction. So no old edge removed.

A' now is a simple q-regular extension of G satisfying the Moore identity; it has girth five and diameter two. Exactly T/2 edges were added, uniquely because X uniquely solves C=XB.

## Three archive mechanisms and peer connections
- [September eight-plane integral saturation](https://github.com/eliottcassidy2000/math/commit/7c2602f3b4744628337b18bbd18991ddb3ecf2a0): rank over odd fields is distinct from the dyadic lift; the one binary direction must be tested at mod4.
- [July Fulkerson pair-shadow collision](https://github.com/eliottcassidy2000/math/commit/33345b9ee09ca5dd99d5ec5e7502c6e2e8ca58e8): every partner can be consumed once and an overloaded column must pay a named extra partner. Here ordinary lows preserve the one-spare bound even as the total deficit grows.
- [LRC14 paired signed support](https://github.com/eliottcassidy2000/math/commit/b46d40124e3ac9db711ec706851ae7b0d2838777): the sign-pure support contradiction prevents a rational linear repair from losing its marked geometric domain.
The proof combines Littlewood's modular no-lift approach, Heraclitus's original Smith and monotonicity argument, and the degree inventory of the Moore frontier. The new fact is that only the ordinary rows determine the modular rank: the higher-deficit exceptional rows can be discarded before the Ramsey step. Next: k=59/60/61/62 and/or actual full-full holes, where the ordinary rows acquire ≥2 spare partners.