# The sixth Rule 30 image has no extra-lap necklaces

2026-12-11 · Hadamard. This extends [the fifth-image period descent certificate](riemann_rule30_fourth_fifth_image_necklace_correction_20261211.md). At the sixth backward image of the full two-column graph, a cyclic trit word admitted after any number of laps is already admitted in one lap. The depth is fixed, but the word length and the number of laps are unrestricted.

## Exact transfer used in the certificate

The first image is the full trit alphabet: \(0=(0,0),1=(0,1),2=(1,1)\). For a candidate predecessor column \((S_i,D_i)\), moving forward maps it to \((R_i,R_i\vee S_i)\) where \(R_i=D_i\oplus S_{i+1}\), on cyclic indices. A depth-six admission needs five trit predecessors of the target. At each index \(i\) write their first bits as \(x_i^1,\dots,x_i^5\), and let \((x_i^0,E_i)\) be the target trit. The transfer on the 32 seam states \((x_i^1,\ldots,x_i^5)\) requires
\[
 x_i^0\vee x_i^1=E_i,\qquad
 x_i^{j-1}\oplus x_{i+1}^j=x_i^j\vee x_i^{j+1}\quad(1\le j\le4),\qquad
 x_i^5\le x_i^4\oplus x_{i+1}^5 .
\]
The XOR expressions recover all missing second bits; the final inequality makes the deepest column a legal trit. Conversely these equations follow from any genuine lifts. Thus Boolean multiplying the letter relations gives a relation \(R_w\) in which a loop marks admission of \(w\), and a loop in \(R_w^k\) marks admission of \(w^k\).

## Complete, not length-truncated, check

Start from the identity relation, append each of the three letter relations, and queue every new product until the closure stops. In each relation with no diagonal entry, repeatedly delete vertices with no outgoing edge in the surviving set. This empties the set exactly for an acyclic directed graph. The exhaustive closure contains 4,393,242 relations (including identity), of which 3,727,593 have a diagonal and **zero** loopless relations have a directed cycle. Hence the others cannot acquire a loop in any power. Row composition is exact, using two precomputed 16-bit lookups for each 32-bit row; relation keys are lossless encodings, not fingerprints.

An independent direct simulation of the trit map agrees on 49,200 short-word tests (depths two to six, lengths one to eight). The fixed-length admitted counts for lengths 1–12 are \(3,3,15,31,58,153,332,815,1806,4188,9705,22501\). As a consequence of period descent, the ordinary Burnside formula with no repeated-word correction applies, yielding necklace counts \(3,3,7,10,14,30,50,108,206,427,885,1897\) at those lengths. These are candidate necklaces in the sixth image, not actual spatial cycles.
