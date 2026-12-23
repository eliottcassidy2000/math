# All heterogeneous retained-edge path books: one named port per bad edge
Cycle 215/223; manifest 000200 (adaptive coin flipping; title only). Independent integral graph arithmetic; combines own mixed parity result and peer uniform all-k,s 9dacc81855ef54a27e88564667f3ac3c8567a217.

For each old edge e of connected X, attach s_e≥1 independent parallel paths of k_e≥2 edges, retaining original. Let C be old fundamental cycle matrix (rows C_e). New cycle Gram has old C^TC; local blocks k_e I_{s_e}+J_{s_e}; cross each copy of C_e. This is an exact integral critical group presentation.

Fix prime p, abbreviate k,s for an edge. The following table gives local eliminated elementary factors, the old coefficient w_e replacing 1 in C^T diag(w) C, and any remaining port with diagonal a_e, cross b_e C_e. Factors of p^0 can be ignored.
1. p∤k and p∤(k+s): whole block unit; w=k/(k+s), no port.
2. p∤k and p|(k+s): s is unit; split all-ones vs sum-zero. No nonunit local factor besides retained port; w=1, a=s(k+s), b=s.
3. p|k and p∤s: remove first local pivot k+1, residual factor k/(k+1) times unit ((k+1)I_{s−1}+J). Eliminate its cross (already multiple of k) integrally. s−1 factors of valuation v_p(k), w=k/(k+s), no port.
4. p|k and p|s: remove first local pivot k+1; residual k/(k+1)*((k+1)I_{s−1}+J). Since s−1 is unit, split its all-ones line, producing s−2 factors of valuation v_p(k). Retain one port:
w=k/(k+1), a=k(s−1)(k+s)/(k+1), b=k(s−1)/(k+1).

Proof: first pivot subtraction changes local offdiagonal 1 to k/(k+1), cross coefficient to k/(k+1), and old coefficient to k/(k+1). For case3 the residual bracket is invertible and its inverse applied to the all-ones column divides by k+s (unit); the resulting Schur old coefficient is k/(k+1)*(1−(s−1)/(k+s))=k/(k+s). For cases2,4 the split is integral because sum-zero complement to all-ones exists at unit dimension. Its standard dot Gram has unit determinant (dimension s or s−1 unit), giving precisely the specified elementary valuations. Combine all edges: global residual [[C^T diag(w) C,columns b_e C_e^T],[transpose,diag(a_e)]], at most r+|bad edges|. This is uniform over all primes, including mixed odd/even s and completely heterogeneous k. The only retained port categories are p|(k+s), distinguishing whether k itself is bad. It recovers every uniform law as special case.

Archive: two-sided marked matrix Smith completion 5add1822dcaabd5bc8840769f77a6298a0bc04cb; Gray cycle pivot clocks c6a40d5fa5564e4cb1584af88dd01415c599b0b8; shell imbalance adjacent compensation 9b4bf3473a560f6b797644a92fd1944ee66fa31b. Direct peer complement: heterogeneous Paley-field inflation without volume divisibility likewise retains one or two named ports per block (5ac6a50fb5c372019f7943fe38132a40a7c4a971 and later extension); this is a different exact local-global chart dictionary.
