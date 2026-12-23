# 217: Tournament triangle parity forces cubic-order threshold wiring

Source [parity.tex](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000217-hypercube-slicing-lower-bound/tex/parity.tex) and intro reread, earlier full source. It proves that a depth-two threshold circuit computing parity on k>=4 free bits, even allowing direct input-to-output wires, must wire EACH input to at least (k-1)/(98 ceil(log2 k)) first-layer gates. We transfer the result to parity of cyclic triangles on an n-vertex tournament, using the exact matching seam rather than treating all C(n,2) variables as independent parity.

Let F(x) be cyclic triangle parity, written in reversal bits along the edges of K_n. As in [session 199](https://github.com/eliottcassidy2000/math/commit/f12896612bf1e3a91e1d02001d99cde842eafe5e), its binary quadratic polar matrix is B^T B for vertex-edge incidence B. Its linear coefficient for e=(i,j), i<j, is j-i-1 mod2.

A coordinate subcube of free edges S can restrict F to affine Boolean parity of ALL S only if S is a matching: any two incident free arcs retain a nonzero quadratic coefficient. If S is a matching of k edges, its linear coefficient vector after fixing the other arcs is an affine map from the fixed bits, whose linear part consists of the restricted polar rows.

For any linear combination of these rows, put v in F2^n equal to the incidence vector of the selected matching edges. The combination vanishes iff v takes equal values at the endpoints of every edge outside S. K_n minus a matching is connected for n>=3. Hence v must be constant, and since the selected edges are disjoint this is either empty selection or the entire perfect matching. Consequently:
* if S is not perfect, the coefficient vector has full rank k, and every vector is attainable equally often;
* if S is perfect, rank k-1, and the single condition is that its coefficients sum to zero. The fixed linear offset indeed has sum zero: sum_{(i,j) in S}(j-i-1) congruent sum of all labels minus n/2 = n²/2, which is even.
Therefore a full-parity restriction on any prescribed matching S is possible iff S is not perfect or k is even. In particular the largest such subcube dimension is
k_n=floor(n/2) if n odd or n=0 mod4;
k_n=n/2-1 if n=2 mod4.
This is sharp, and every named arc lies in a matching of the maximal allowed size. The maximum matching case has probability of obtaining all-one coefficients 2^(-k+1) when k even and zero when k odd; a nonperfect matching pays 2^-k.

## Wire transfer

Let a depth-two real threshold circuit compute F exactly on every tournament orientation, with first-layer gates arbitrary threshold functions and the output threshold allowed to read raw inputs. Fix a named input edge e. Choose a size-k_n matching containing e and fix all other orientations to make F full parity or its negation on that matching. Restriction leaves a depth-two circuit of the same form. The source's parity wire theorem forces at least (k_n-1)/(98 ceil(log2 k_n)) first-layer gates depending on e in the restriction, hence at least that many in the original circuit. Summing over all N=C(n,2) edge inputs gives the lower bound
number of input-to-first-layer wires >= C(n,2)*(k_n-1)/(98 ceil(log2 k_n)) = Omega(n³/log n).
This applies for k_n>=4. It is a lower bound in terms of tournament vertices, not raw input count; it is Omega(N^(3/2)/log N). No lower bound for arbitrary deeper circuits follows from this restriction alone.

Three archive roots: [tournament triangle parity spectral cut](https://github.com/eliottcassidy2000/math/blob/main/research/kaczynski-tournament-triangle-parity-spectral-cut-read-packing.md), [ten-label Hamming matching](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ten_label_matching_hamming_20261018n.md), [Petersen missing torsion bit](https://github.com/eliottcassidy2000/math/blob/main/research/m05-petersen-tournament-seam-code-and-seven-point-torsion-repair.md). Peer Hardy's constant-restriction matching law gave rank loss at the paired boundary; here the same exact rank translates into a wire budget, and n=2 mod4 necessarily loses one free parity bit. This is a direct theorem for tournament triangle parity, not a resolution of the general polynomial hierarchy.
