# Mixed even/odd triangle books: bicycle-space control of the second Smith digit
Cycle 214/223; manifest 000199 (Ajtai–Linial; title only). Independent integral graph theory.

For graph X connected with m edges,n vertices,r=m−n+1, attach s_e≥1 triangles per retained edge, allowing parity to vary. Let O,E be odd/even s_e edges, C fundamental cycle incidence matrix. New cycle Gram has old block C^TC, local blocks 2I_(s_e)+J_(s_e), and cross row C_e repeated s_e times.

Over Z₂, for odd s_e split its all-ones line from sum-zero, contributing s_e−1 cheap factor2 and eliminate the remaining unit scalar. For even s_e eliminate one local pivot 3; remaining local block 2(I+J/3), cross 2C_e/3, old coefficient 2/3. Its s_e−1 remaining coordinates are odd in number, so split their all-ones from sum-zero: s_e−2 cheap factor2, retain one scalar. Consequently, after all unit eliminations, the remaining critical group is cheap C₂'s (number Σ_O(s_e−1)+Σ_E(s_e−2)) plus coker(2Q), with
Q=[[C^T diag(u_e) C, ( (s_e−1) C_e^T/3 )_(e∈E)], [transpose, diag((s_e−1)(s_e+2)/3)_(e∈E)]],
u_e=1/(s_e+2) on O and 1/3 on E. This single p-integral residual retains exactly the even book named rows. Nothing is rounded or discarded. For odd primes eliminate all new 2-pivots; the weighted cut Laplacian has weights (s_e+2)/2.

Thus the total number of nontrivial 2-primary factors is r+Σ_e(s_e−1). More sharply, write r_O for the cycle rank of the spanning subgraph with only O edges (isolated vertices included), and b_O for its binary bicycle dimension (radical of its cycle Gram modulo2). Since Q mod2 is [[C^TC,C_E^T],[C_E,0]], its nullity is
|E|−r+r_O+b_O.
Proof: lower equation C_E x=0 confines the old cycle to O, a space of dimension r_O. Upper equation soluble for y iff C^TC x annihilates ker C_E, precisely the bicycle radical condition of dimension b_O. For each such x, y has |E|−rank(C_E)=|E|−r+r_O independent choices. This nullity is exactly the number of 2-Smith factors of height≥2 (from 2Q). For all odd s, reduces to old bicycle dimension; all even s yields n−1, agreeing with the uniform cut theorem. This is an exact mixed parity dictionary for which register spans higher torsion, not an assumption that odd/even book contributions are additive separately.

Archive: K_n even-cut bicycle and tile graph mod12 5ebd56fbed4c6709d458722c91104f42d5b08bbb; mixed Frobenius parity Smith defect3 20743ba2d24e4f2fb1e94b1adf860c4a5e00818a; mixed-parity cube diagonalization d5f241af723960cb9e33d9aacb218b3e47ca34a6. Peers' odd/even uniform triangle book theorems are the two boundary cases; heterogeneous DRT weighted Smith supplies a parallel mixed local gluing phenomenon.
