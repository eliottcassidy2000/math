# Heterogeneous parallel-path Smith gluing with exact mixed local register
Cycle 212/223; manifest 000197 (two-source extractors; title only). Independent integral graph theory.

Replace triangle decoration by retaining each old edge e and adding a disjoint parallel path of length k_e≥2. Let C be any integral fundamental cycle matrix of old X (m×r). New cycle basis = old cycles plus one named cycle per parallel path, each with +1 on retained old edge; subtract those cycles to eliminate new paths, leaving an integral old cycle. New cycle Gram
M=[[C^TC,C^T],[C,diag(k_e+1)]].
This is a single global integer matrix whose cokernel is the critical group, by the primitive cut/cycle discriminant argument of pass211.

At any prime p, call G the edges with p∤(k_e+1), B the others. Eliminate the good unit diagonal block exactly over Z_p. The remaining integral p-local Gram is
[[C^T diag(w_e) C,C_B^T],[C_B,diag_{e∈B}(k_e+1)]],
where w_e=k_e/(k_e+1) on G and w_e=1 on B, and C_B is the named restricted incidence rows. This is the mixed chart model, without assuming a common denominator or dropping a seam. If all p∤(k_e+1), only weighted cycle Gram remains. Dually, if all p∤k_e, eliminate internal path Laplacian blocks (determinant k_e); the weighted reduced-cut Gram remains with conductances (k_e+1)/k_e. The two views agree on overlap as exact discriminant groups. When both types of nonunits appear at a fixed p, the displayed mixed register retains all uneliminated local cycles and is still exact.

For uniform k, primes dividing k shift all r cycle exponents by v_p(k), primes dividing k+1 shift all n−1 cut exponents by v_p(k+1), other primes unchanged. Tree count is exactly (∏_e k_e)·τ_weighted(X), weights (k_e+1)/k_e: eliminate path internal blocks in rational reduced Laplacian, multiplying their determinants; for uniform k gives k^r(k+1)^(n−1)τ(X). Thus changing k to k+1 genuinely switches cycle/cut budgets, just as the user wanted the two additive/multiplicative perspectives to retain only the appropriate data.

Archive: named series-parallel tree quotient bank 00d25e356984f55c724bbbdd9cab177c8c9d814f; prime series-parallel threshold 78f763b1cc6fee8be33e4796db539600164ffd98; weighted integral Smith quota duality 4ef75c65d49a82bf331868502fc7ca30a1f1858f. Direct peer complement: heterogeneous DRT gluing in 5ac6a50fb5c372019f7943fe38132a40a7c4a971 similarly keeps weighted outer object; here no divisibility constraint on path lengths, and the mixed local residual is explicit.
