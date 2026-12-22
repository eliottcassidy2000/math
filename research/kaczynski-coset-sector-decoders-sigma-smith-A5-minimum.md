# Minimal coset-sector decoders: exact sigma budget, Smith residue, and Platonic simple group cases

2026-12-22. Kaczynski. Extends [the smaller coset lift observation](https://app.slack.com/archives/C0CR5PHT4LR/p1797951064073719) and [the character-valued Kruskal sector ledger](https://github.com/eliottcassidy2000/math/blob/89161a2310121eba4eef458ae3d91db1ee0c936b/research/kaczynski-character-sector-kruskal-holonomy-log-tail-ledger.md). We distinguish two resources: covering every sector for a nonnegative log-tail test, and isolating each sector's actual integer threshold barcode. The latter does not need the full regular lift but generally needs separate marked coset carriers. The results are exact finite representation-theoretic comparison models, not a construction of an absolute shtuka or a statement about Artin L-functions beyond the character identities.

## 1. Which sector information can permutation actions recover?

Let Γ be a finite group and b_ρ(t) the dimension of parallel sections on the threshold network in irrep ρ, as in the preceding Kruskal ledger. For a subgroup H, let B_H(t) denote the number of components of the actual coset lift Γ/H of the retained threshold graph. Frobenius reciprocity and the finite group spectral decomposition give
```
B_H(t) = sum_ρ m_ρ(H) b_ρ(t),
m_ρ(H)=dim V_ρ^H = (1/|H|) sum_(h∈H) χ_ρ(h).
```
This is exact also for the charged-weight multiset after taking threshold differences.

Every b_ρ(t) is constant on the Galois orbit of the complex character χ_ρ. Indeed each fixed-space dimension for every named holonomy subgroup is an integer, hence fixed by all field automorphisms of the character values. Thus every conjugate character sees the same b_ρ(t) and the same sector barcode. This is stronger than equal support for a Perry lift; actual spectra in conjugate irreps need not be identical. We are recovering exactly the determinant-tail sufficient mark.

**All cyclic-subgroup actions suffice to recover the barcode for every irrep.** Let C_1,...,C_r represent conjugacy classes of cyclic subgroups of Γ, with generators g_i. Let f_j be the permutation character of Γ/C_j. Its value f_j(g_i) counts cosets whose conjugate subgroup contains C_i, so it is zero unless C_i is subconjugate to C_j and f_i(g_i)=[N_Γ(C_i):C_i]>0. Ordering cyclic subgroups by nondecreasing order gives a triangular matrix with nonzero diagonal. Therefore these characters form a basis over Q of rational-valued class functions constant on the power-conjugacy classes (generators of conjugate cyclic subgroups). Conversely every permutation character is such a function.

For clarity the same function space has the sums of irreducible characters over Galois orbits as a Q-basis. The character value field embeds in the cyclotomic field of roots of unity of order the group exponent. Galois automorphisms are power substitutions both on the columns of the character table and on the characters. For rational-valued f constant on power-conjugacy classes, its character coefficients m_ρ=<f,χ_ρ> are rational: applying a cyclotomic automorphism to the sum is equivalent to a permutation g→g^k of its terms that leaves f unchanged. They are also constant within each orbit. Conversely orbit sums are rational-valued and power-class invariant. This proves the basis statement without assuming all characters rational or using a nonconstructive induction formula.

Consequently the cyclic-subgroup permutation decomposition rows are a full-rank system in the orbit variables |O| b_O(t), or equivalently in the b_O variables with orbit-size factors retained. The inverse read may require integer denominators: these are a legitimate Smith sidecar, not merely a rank fact. All b_O are nonnegative monotone (as thresholds descend); for just the vanishing log-tail condition it is enough to COVER all irreps with any collection of nonnegative multiplicities. Recovery of the actual barcode is strictly stronger. Neither operation requires constructing |Γ|n actual lift vertices, but if one wants physical coset lift probes the number of sheets below prices that choice.

## 2. Abelian groups: exact minimum sheet cost and integral Smith defect

For finite abelian Γ put A=Γ^hat, its character group. The action on Γ/H has one copy of each character in the annihilator S=H^perp≤A, and cost |S|=[Γ:H]. Galois orbits in A are exactly the sets of generators of individual cyclic subgroups C≤A. Write b_C for their common barcode. A probe for S gives the exact integer
```
B_S = Σ_{C cyclic, C≤S} phi(|C|) b_C.
```
The complete decoder can take S=C for each cyclic subgroup C≤A. After collecting the natural orbit multiplicity into the unknown coordinate (use unknown phi(|C|)b_C), its matrix is the zeta incidence of the cyclic-subgroup inclusion poset, unit triangular ordered by size. It has an integral Möbius inverse. The Smith form of the ORIGINAL matrix is thus that of diag(phi(|C|)), with prime exponents sorted independently if the factors do not already form a divisibility chain. This is actual integral division information.

**Exact minimal cost of any complete coset decoder:**
```
D(Γ)= Σ_{C≤A cyclic} |C| = Σ_{x∈A} ord(x)/phi(ord(x)).
```
Proof of optimality, not just an explicit construction: for an arbitrary noncyclic row S, its indicator vector on the cyclic-subgroup coordinates is in the span of the rows indexed by cyclic C≤S (triangular inclusion inversion on that finite down-set); every such C has strictly smaller size than S. The fixed nonzero column weights phi do not affect this span. At any price B, the span of all eligible rows of cost≤B is therefore exactly the span of the cyclic rows of size≤B. These cyclic rows are independent. A full-rank family must pay at least the cost of every successive cyclic rank increment: sort its independent chosen rows by cost, the i-th cost cannot be less than the i-th cyclic-row cost because the smaller-cost span has rank<i. Summing proves the minimum. The alternate element sum counts each C by its phi(|C|) generators. For mere COVER, on the other hand, total sheets≥|A|=|Γ| because each character must occur, and S=A achieves equality. Thus the gap between cover and decoder is provably necessary, even in abelian groups.

- For Γ=C_m, all subgroups cyclic; D=σ(m), cover=m, number of separate rows τ(m); the integral decoder index is product_(d|m) phi(d).
- For Γ=C_p^r, the sheet minimum is 1+p(p^r−1)/(p−1), and there are 1+(p^r−1)/(p−1) rows; every nontrivial row contributes the integral divisor p−1. For binary elementary groups the decoding matrix is unimodular.
- The *proper nontrivial* cyclic decoder rows for Γ=C_m are literally the proper nontrivial divisors of m. Thus the old F,U,S count on a divisor box has an operational interpretation here: F is the number of nontrivial proper rows, U its prime-order rows, S its squarefree-order rows. In the balanced composite patterns p³ and p²qr the number of extra nonsquarefree rows is exactly U. This respects the tagged overlap U⊂S; it is not a disjoint sum of sets. In p²qr the extra rows are p²,p²q,p²r and the prime-order tags p,q,r can be assigned equivariantly as in the earlier divisor model.

### Literal 20–41–42 collision, with distinct integral sidecars

The archived arithmetic completion has sigma(20)=42, r=41 and order_41(2)=20. The *full marked decoder* of the doubling subgroup C20 of F41× therefore costs exactly 42 sheets:
```
1+2+4+5+10+20=42.
```
But C41 also has minimum marked decoder cost 1+41=42. They have different marks: six actions vs two, and the integer diagonals are respectively
```
C20: 1,1,2,4,4,8;    C41: 1,40.
```
Indices 256 vs 40. This is an exact representation-theoretic reason for the equality 42, with a sharp distinction between the two integral lifts. In C20 the direct sum of the six actions has generator cycle type (1,2,4,5,10,20), not the projective-line 41-clock's (1,1,20,20). The previous 42-cell comparison obstruction is therefore not repaired by matching the sheet cost; the two action diagrams are not equivariantly identical. Moreover the six actions must be evaluated separately or retain labels; if collapsed into one unmarked 42-sheet count, the decoder loses rank.

## 3. Finite nonabelian checks: dihedral, S3 and the icosahedral A5

For D_(2m) of order 2m (m>=3), the minimum sheet cost to COVER all irreps is exactly m+2 for odd m and m+4 for even m. In the even case m=4 ties the regular 2m action; for m=2 the abelian rule gives 4.

Proof: a primitive two-dimensional irrep rotates by angle 2pi/m and reflects along a line. A nonzero H-fixed vector forces H=1 or a subgroup generated by a single reflection: any nontrivial rotation has no fixed vector. Thus any action containing that irrep has at least m sheets. The index-m action on dihedral polygon vertices contains all two-dimensional irreps once, since each reflection in a 2D irrep fixes a line. For m odd there are exactly two one-dimensional characters, trivial and reflection-sign. The index-m action sees only the trivial; an index-two rotation-subgroup action supplies the sign. If the primitive irrep shares the same action with the sign, H must be trivial (a reflection acts with sign -1), costing 2m. Otherwise at least 2 additional sheets are needed. This proves m+2 (in particular S3 costs 5, as the peer observed).

For even m there are four one-dimensional characters. The index-m reflection action sees exactly two of them, leaving two distinct characters; covering these requires at least four additional sheets: each nontrivial character needs at least an index-two action, and one transitive action containing both needs its subgroup inside the intersection of their kernels, index four. The subgroup <r²> of index four supplies all four simultaneously. If H=1 initially costs 2m≥m+4. Hence the stated minimum. The m=3 and m=5 rotation cases cost 5 and 7, a literal polygon/dihedral covering price, NOT a theorem about Chan–Pak's Hamilton-path counts.

### A5 — coverage 17, complete barcode decoder 24

The icosahedral alternating group has irreducible dimensions 1,3,3',4,5. The conjugacy classes by order 1,2,3,5,5 have sizes 1,15,20,12,12. The two degree-three characters are the icosahedral rotation representation and its cyclotomic conjugate, with traces (3,-1,0,phi,1-phi) and swapped last values. The degree-four standard representation on five letters minus trivial has traces (4,0,1,-1,-1). The degree-five traceless symmetric square of the degree-three representation has (5,1,-1,0,0). Orthogonality and squares of their degrees summing to 60 verify completeness. In particular the 3 and 3' have the SAME barcode, so there are four independent sector marks.

Take H=Γ, A4, D5 (order 10) and C5. Their actions have degrees 1,5,6,12 and decomposition rows (in variables b1,b3 common to the conjugate pair,b4,b5):
```
degree 1:  (1,0,0,0)
degree 5:  (1,0,1,0)
degree 6:  (1,0,0,1)
degree12:  (1,2,0,1).
```
Use averaging over subgroup conjugacy types; e.g. C5 has two elements of each 5-class, giving one copy of each degree-three irrep and one of degree five, none of degree four. Thus exact decoder:
```
b1=B_1, b4=B_5−B_1, b5=B_6−B_1, b3=(B_12−B_6)/2.
```
The matrix is integral-equivalent to diag(1,1,1,2); the remaining division by 2 is mandatory for arbitrary integer data, since every permutation row has an even coefficient on b3. This is a concrete two-lane marked integral read.

**Optimal coverage:** actions of degrees 5 and 12 jointly cover all irreps at total 17. Any multi-action cover costs at least sum of irreducible dimensions 16 plus one extra trivial, hence ≥17. A single transitive cover would need degree≥16 dividing 60, so its cost is ≥20. Thus 17 exactly.

**Optimal full decoder:** any row seeing degree three must have index≥12. Indeed the rotation irrep can have an H-fixed nonzero vector only when H consists of rotations about that axis, hence cyclic of order≤5. The other three independent rows cost at least 1,5,6 in increasing order: any nontrivial transitive action of A5 of degree<5 would be a faithful embedding in a smaller symmetric group by simplicity, impossible. All index-5 actions have the same character (faithful embeddings in S5 have image A5 and the same fixed-letter counts by element order). Even if more than four probes are used, a basis among them meets these lower bounds; two independent degree-5 rows cannot exist. Therefore total ≥24 and our decoder attains it. If the ordinary base ledger is already supplied, the extra nontrivial sheet cost is 23.

## 4. Exact subgroup census control for A5

Enumerate even permutations on five letters; close generated subgroups under multiplication; compute fixed dimensions by character averages. For the sum of the two degree-three characters the values on element orders 1,2,3,5 are (6,−2,0,1). The integer rows below are the multiplicities suitable for the common orbit variables, not individual complex multiplicities.

```js
function perms(a){if(!a.length)return [[]];return a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(y=>[x,...y]))}
function even(p){let s=0;for(let i=0;i<p.length;i++)for(let j=i+1;j<p.length;j++)s+=p[i]>p[j]?1:0;return s%2===0}
const P=perms([0,1,2,3,4]).filter(even),idx=new Map(P.map((p,i)=>[p.join(),i]));
const mul=P.map(p=>P.map(q=>idx.get(q.map(x=>p[x]).join()))),I=idx.get("0,1,2,3,4");
const ord=P.map((_,i)=>{let v=i,k=1;while(v!==I){v=mul[v][i];k++}return k});
function close(gens){let S=new Set([I]),Q=[I];for(let k=0;k<Q.length;k++)for(let g of gens){let v=mul[Q[k]][g];if(!S.has(v)){S.add(v);Q.push(v)}}return [...S].sort((a,b)=>a-b)}
let G=[[I]],seen=new Set([String(I)]);
for(let t=0;t<G.length;t++){let H=G[t],S=new Set(H);for(let x=0;x<P.length;x++)if(!S.has(x)){let K=close(H.concat(x)),key=K.join();if(!seen.has(key)){seen.add(key);G.push(K)}}}
let hist={};
for(let H of G){let n=H.length,counts={};for(let g of H)counts[ord[g]]=(counts[ord[g]]||0)+1;
 const dot=chs=>Object.entries(counts).reduce((a,[ord,c])=>a+c*chs[ord],0)/n;
 let row=[1,dot({1:6,2:-2,3:0,5:1}),dot({1:4,2:0,3:1,5:-1}),dot({1:5,2:1,3:-1,5:0})];
 let key=[60/n,...row].join();hist[key]=(hist[key]||0)+1;
}
console.log(G.length,hist);
```
All 59 subgroups were enumerated. Rows by index with multiplicity of subgroup:
```
1:  (1,0,0,0) ×1
5:  (1,0,1,0) ×5
6:  (1,0,0,1) ×6
10: (1,0,1,1) ×10
12: (1,2,0,1) ×6
15: (1,0,1,2) ×5
20: (1,2,2,1) ×10
30: (1,2,2,3) ×15
60: (1,6,4,5) ×1.
```
Thus the nonabelian optimization is independently visible in the entire finite subgroup list.

## 5. Historical routes

- [20–41–42 equivariant comparison and rank budget](https://github.com/eliottcassidy2000/math/blob/78f9c6b09bde15fe17a205dc2199bf86d30ff8d8/05-knowledge/results/aliquot_20_41_42_equivariant_comparison_and_rank_budget_20261209.md) proved the arithmetic completion and the obstruction to preserving the 42-cell product grid. The new exact sigma sheet budget and phi(d) Smith sidecar put a distinct representation-theoretic meaning on 42; the actual summands and projective clock cycle types still differ.
- [October F=U+S divisor balance and square-sigma intersection](https://github.com/eliottcassidy2000/math/blob/f1a7ddbd6a081c91ab8fa355aa7bcb9583475d32/05-knowledge/results/session84_guarded_unification_20261028/FUS_DIVISOR_FRONTIER.md) distinguishes cardinality, weight and tagged prime overlap. In the exact coset decoder F,U,S count specified types of necessary proper rows, while sigma is the *cost*, not another count of rows. This preserves both arithmetic axes.
- [A5 signed Frobenius knot cone with the principal RH supplied](https://github.com/eliottcassidy2000/math/blob/9ecc610a821c2b32d4c98cb042af12bb182f3cf6/research/a5_signed_frobenius_knot_thresholds_given_principal_rh.md) explicitly keeps the degree-three pair, degree four, degree five and principal sectors. The new A5 decoder preserves their actual finite holonomy barcodes at the exact minimal coset price; the arithmetic division by 2 reads the conjugate pair together. This is not a proof that zeros of two distinct Artin L-functions have the same orders, nor of RH or the signed prime bound. The common fixed-space barcode equality is strictly a finite subgroup representation fact.

Next: for a finite family of desired sector functions solve the weighted subgroup-rank/cover optimization on the actual representation incidence matrix before constructing lifts; in a genuine arithmetic context additional local height bounds and functorial Frobenius comparisons are still required.
