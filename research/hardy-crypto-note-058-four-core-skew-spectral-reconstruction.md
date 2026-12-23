# 000058 — Four-core skew spectral reconstruction and exact chirality threshold

Source encounter: [pinned 000058](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000058-minrank-to-lpn), README opening scope. Independent skew spectral tournament geometry, no cryptographic minrank analysis.

Continue [000056](https://github.com/eliottcassidy2000/math/commit/e867329cd4b7d26635adf6521da214b720e341d6) and [000057](https://github.com/eliottcassidy2000/math/commit/2e7996367ab497cebfec4f19177534c21ceadd80). For a core skew sign matrix K inflated by transitive paths of lengths a_i, define
D_a(x)=((x+1)^a+(x−1)^a)/2,
E_a(x)=((x+1)^a−(x−1)^a)/2.
Then
det(xI+A)=Σ_{P even} Pf(K_P)^2 ∏_{i∈P} E_(a_i)(x) ∏_{i∉P} D_(a_i)(x).
The spectrum is switching invariant (diagonal sign conjugation). This is a full characteristic polynomial extension of the earlier parity-only Pfaffian reduction.

Proof: for a transitive skew block B, xI+B±J are triangular with diagonals x±1, respectively. By determinant lemma det(xI+B)=D_a and 1ᵗ(xI+B)^-1 1=E_a/D_a. The skew inflation has diagonal blocks xI+B_i, and cross blocks K_ij 1_i1_jᵗ. Apply Sylvester determinant identity to factor out all diagonal blocks, leaving det(I+K diag(E_i/D_i)). Expand its principal minors; odd skew determinants vanish and even ones are squared Pfaffians. Denominators cancel. This proves polynomial identity (invertibility over the rational function field is enough).

## Full reconstruction for a four-point nonround core
For K the unique ordinary nonround four-point switching class we have |Pf K|=3 and each smaller even Pfaffian magnitude1. A transitive core has all magnitudes1 and its transitive inflation is transitive of total size n. Subtracting the two polynomial expansions gives
chi_A(x)=D_n(x)+8 E_(a1)(x)E_(a2)(x)E_(a3)(x)E_(a4)(x).
This determines the unordered multiset of positive lengths exactly: substitute y=(x+1)/(x−1) and divide chi−D_n by 8(x−1)^n/16 to obtain ∏(y^{a_i}−1); factor into cyclotomic polynomials. Multiplicity of Φ_d is precisely #{i:d divides a_i}, so descending divisor inversion recovers each number of lengths equal to d. No heuristic spectral fingerprint.

The automorphism group of the four-point nonround switching class is A4: exactly two named nonround switching classes at size4, interchanged by relabeling of odd parity (normalize a source and observe cyclic orientation of the other three), hence stabilizer the unique index-two subgroup of S4. The unique directed-path core decomposition means a switching-class isomorphism is exactly a core automorphism matching path lengths, no internal order choices. Therefore among four-core classes:
- if any path lengths coincide, unordered lengths identify a SINGLE ordinary switching class;
- if all four lengths distinct, the S4 ordering orbit splits into exactly TWO A4 orbits. They are related by converse: reversing all arrows reverses f-paths and their core triple products; an odd permutation takes the opposite core back to the original one, changing length ordering parity.
Thus the earliest four-core skew-cospectral *distinct ordinary switching classes* occur at n=10 from lengths (1,2,3,4) with an odd exchange. They are precisely a converse pair; the skew spectrum determines the merged-by-converse class within this four-core family at every n. No claim that other core sizes cannot share the same spectrum, or that global switching-class spectra determine classes.

Direct verification: all positive ordered four-block compositions through n12, 5643 exact integer determinant evaluations at x=0,...,n (enough to determine each polynomial). The formula always agrees. Distinct spectra by length orders n4..12:
[{"n":4,"spectra":1},{"n":5,"spectra":1},{"n":6,"spectra":2},{"n":7,"spectra":3},{"n":8,"spectra":5},{"n":9,"spectra":6},{"n":10,"spectra":9},{"n":11,"spectra":11},{"n":12,"spectra":15}].
No collision across different length multisets.

Three archives:
* [October cosine twin, cyclic/transitive skew spectrum](https://github.com/eliottcassidy2000/math/commit/1583647c5312fa31f09f3da4957088146c5ebe03): a transitive core gives exactly its old shared spectrum, whereas Pfaffian3 produces one factorizable correction.
* [July two-fold metagraph and lonely-runner Gram bridge](https://github.com/eliottcassidy2000/math/commit/217ebe12a9b0e2f56938d2e5ea808f267b025f96): the spectral invariant sees unordered core lengths, while one alternating-permutation bit distinguishes the two nonmerged types.
* [June THM499 spectral-reframe boundary and H gaps](https://github.com/eliottcassidy2000/math/commit/28036b5a381a46d33ffa1e0b06d51a5b06d3ff2): the new exact positive reconstruction theorem is scoped to a specified four-core subfamily, not universal Hamilton path or graph spectral reconstruction.
Peer work on signed Galois spectra and repeated root menus asks precisely what global polynomial can forget; the here-lost bit is only the chiral ordering, starting at 1+2+3+4=10, and no scalar change to the full skew spectrum can recover it. This is an exact restricted metagraph dictionary, not a proof of general A000568, Chan-Pak or an open Erdős problem.
