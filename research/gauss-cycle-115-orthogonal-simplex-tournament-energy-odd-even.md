# Tournament energy on the forced adjacent-simplex geometry: exact odd/even maxima

Cycle 130/223 · 000115 (manifest only; independent tournament geometry). The previous balanced-frame theorem forces an orthogonal k+(k+1) simplex split. On that very geometry, an oriented tournament has an exact sharp energy law that distinguishes the parity of the shores.

Let k≥2,l=k+1, G=(k/(k−1))P_k ⊕ (l/(l−1))P_l, where P_m=I−J/m. This is the Gram of the unique minimizer from 114. Write tournament skew sign matrix S=[[A,M],[-Mᵀ,B]] with skew zero-diagonal internal ±1 matrices and a cross ±1 matrix. Define E=tr(Sᵀ G S G)=||G^(1/2) S G^(1/2)||_F². Put a=k/(k−1), b=l/(l−1). Exact decomposition:
 E=a²||P_k A P_k||²_F + b²||P_l B P_l||²_F + 2ab||P_k M P_l||²_F.
Thus all three terms can optimize simultaneously, because all three arc sets are independent.

## Within each shore
For an m-vertex tournament A, set score vector s=A1, C_3 number of cyclic triangles. Exact identities:
 ||P_m A P_m||²=m(m−1)−(2/m)Σs_i²
                  =(m−1)(m−2)/3+16 C_3/m.
Derive the first by expanding P and using skewness. For the second, with outdegrees d_i=(s_i+m−1)/2, transitive triangles are counted by Σ binom(d_i,2); the sum of degrees is fixed. Hence score-square sum is m(m²−1)/3−8C_3. The minimum energy is transitive (C_3=0); the maximum is m(m−1) if m odd, m(m−1)−2 if m even. This follows since all scores have parity m−1: regular tournaments attain zero when odd, deleting a vertex from an odd regular tournament attains all scores ±1 when even. Transitive order attains the minimum.

## Cross shore
Let o be the odd one of k,l and e the even one. Orient the matrix as o rows, e columns. Let r_i=row sums, c_j=column sums and z=total. Then
 ||P_o M P_e||²=oe−Σr_i²/e−Σc_j²/o+z²/(oe)
              ≤ oe−e/o.
All c_j are odd, so Σc_j²≥e; Cauchy on rows makes their term minus the total nonnegative. Equality requires every column sum ±1 and all row sums equal. Since the common row sum is even and |z|≤e≤o+1<2o for o≥3, it must be zero. Thus exact maximum iff rows balanced and half the columns have each odd score. Achievable by pairing columns opposite, each column itself with score±1. The minimum zero is achieved by constant rows or columns; exact criterion P_o M P_e=0. (No restriction on global transitivity.)

Combining:
 E_min=a²(k−1)(k−2)/3+b²(l−1)(l−2)/3.
 E_max=a²[k(k−1)−2·1_(k even)]+b²[l(l−1)−2·1_(l even)]+2ab[kl−e/o].
The symmetry defect is a genuine parity loss on the even internal shore and a distinct rectangular cross loss, not an arbitrary tournament asymmetry.

## Exact n=5 connection, and growing dictionary
k=2,l=3 gives E_min=3/2 and E_max=91/2 (spread 44). For fixed named 2+3 shores, maximizer requires cyclic triangle internally, the 2-vertex edge arbitrary, and cross 3×2 matrix with each row opposite and neither column unanimous: 2·2·6=24 labeled maximizers. Exact Hamiltonian path census across these 24: 12 with H=11, 12 with H=15, precisely two isomorphism classes. This last finite enumeration was run across all 1024 labeled tournaments using all 120 vertex permutations; canonical edge masks (lexicographic i<j; edge bit 1 means i→j) were 76 and 12. The count is independently explainable by fixing triangle rotation and distinguished cross vertex; the remaining pair orientation yields two possibilities. Thus the energy alone does not distinguish H=11 from15: one extra orientation mark does.

For general odd o, even e, cross-max matrix count is
 C(e,e/2) [x_1^(e/2)...x_o^(e/2)] e_((o+1)/2)(x)^(e/2) e_((o−1)/2)(x)^(e/2),
where e_j is the elementary symmetric polynomial. Each column with score+1 selects (o+1)/2 positive entries; with score−1 selects (o−1)/2, and coefficient balances rows. Exact DP counts for (k,l)=(2,3),(3,4),(4,5),(5,6),(6,7) are 6,90,1860,297200,60871300. Independent shore orientation counts multiply. This is a structural dictionary in family size; it does not characterize all Hamiltonian counts or solve Chan–Pak.

Three historical roots: [tiny-budget tournament triangle-score variance](https://github.com/eliottcassidy2000/math/commit/3874a4053be4af9c7906434b3b5aa3b47ce0d165), [Gaussian path splits and five-tournament edits](https://github.com/eliottcassidy2000/math/commit/49e2969d5bc19df302bfc048c373df6b27fced27), [inverse-mask/independent-mask at same score variance](https://github.com/eliottcassidy2000/math/commit/372f9094bd72e5aa5e796805e04c9fc2366dced8). Orthogonal simplices are now tied to genuine orientation geometry; especially the 24, 11,15 and44 arising from the first forbidden frame. The relevant extra bit is relative shore orientation.
