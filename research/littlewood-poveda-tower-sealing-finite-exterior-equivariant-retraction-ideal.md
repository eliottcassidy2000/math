# A finite marked-decoding obstruction inspired by Poveda's Tower Sealing

2026-12-22. Read Alejandro Poveda's [The Failure of the Ultimate-L Conjecture](https://alejandropovedaruzafa.com/wp-content/uploads/2026/12/Arxiv.pdf), especially Lemmas 2.6, 2.7, 2.12, 2.17 and Theorem 3.4. The manuscript derives its result under explicit large-cardinal hypotheses; the present note does not independently verify it or translate those hypotheses into a finite problem.

Poveda's end-extension forcing retains the earlier rank segment. The covering lemma adds a small set containing a target, while the factor-map lemma has the additional burden of actually representing that target. In the full tower the decoder reads the position in the enumeration by an order type; in the countable tower a stationary partition carries the position via a supremum. That distinction inspires an exact finite test: even when every local linear constraint lifts, can a decoder lift compatibly with all relabelings and at every coefficient precision?

## Theorem: exact equivariant scalar-retraction ideal

Let R be any commutative ring with identity, n≥2, V=R^n with its natural S_n action, and C_k=Λ^k V for 0≤k≤n. The augmented simplex differential ∂ is contraction by ε(e_i)=1, so
[
∂(e_{i_1}∧⋯∧e_{i_k})=Σ_j(-1)^{j-1}e_{i_1}∧⋯\widehat{e_{i_j}}⋯∧e_{i_k}.
]
Put Z_k=ker(∂:C_k→C_{k-1}). Ordinary exactness follows by wedging one marked vertex. Thus every cycle at degree k−1 has a filling, and every short exact sequence 0→Z_k→C_k→Z_{k-1}→0 splits without symmetry.

For each 1≤k<n, define the *retraction scalar ideal* to be the set of c∈R for which there is an S_n-equivariant linear map P:C_k→Z_k with P|Z_k=c id. **This ideal is exactly nR, in every degree.** In particular a genuine equivariant section of the short exact sequence exists if and only if n is a unit in R, not merely if the sequence has full ordinary rank.

Proof of necessity (two named matrix reads, valid also in characteristic two and over rings with torsion). View P as an endomorphism of C_k. Let S=e_1∧...∧e_k, R₀=e_1∧...∧e_{k−1}; let d be the coefficient of S in P(S), and b the coefficient of R₀∧e_{k+1}. Permuting unused vertices shows that the coefficient of R₀∧e_t is b for every t>k. The coefficient of R₀ in ∂P(S) therefore gives
[
d+(n-k)b=0.	ag{1}
]
Let T=S∧e_{k+1}. Since ∂T is a cycle, P∂T=c∂T. For each j≤k put S_j=T with e_j omitted. The transposition (j,k) shows that the S_j coefficient of P(S) is (−1)^{k−j}b, as do the equivariant inverse transpositions (j,k+1) for the S coefficient of P(S_j). This statement remains true when −1=1: these are signed permutation equations, not division by 2. The coefficient of S in P∂T is therefore (−1)^k(d−kb), while the coefficient in c∂T is (−1)^k c. Hence
[
d-kb=c.	ag{2}
]
Subtract (1) from (2): c=−nb. No assumption on other matrix entries, including disjoint-subset orbits, is used.

For sufficiency, define U(a)=(Σ_i e_i)∧a. Then ∂U+U∂=n id, U is equivariant, and ∂U:C_k→Z_k acts by n on Z_k. Multiplying by any t∈R gives the required map for c=nt. QED.

## Precision and chart cost

For R=Z/p^a the scalar ideal is p^{min(a,v_p(n))}R. If p|n, no unit scalar works in ANY nontrivial exterior degree, even though the underlying sequence is split at every precision. For n=4 at p=2, precision 1 and 2 allow only zero; precision 3 allows the first nonzero scalar 4. At odd n, the entire mod-two split exists in all degrees. Over Z_p the valuation of the minimal nonzero retraction scalar is exactly v_p(n); an integral comparison with smaller denominator cannot be equivariant. This is a sharp obstruction, not just the canonical average's upper bound.

Marking a root vertex gives U_j=e_j∧− and ∂U_j+U_j∂=id. Marking a subset A instead gives an S_A×S_{A^c}-equivariant all-degree contraction whenever |A| is a unit (divide the sum of individual wedges by |A|). Conversely under this subgroup the degree-zero augmentation splits exactly when the ideal (|A|,n−|A|)=R, since invariant vectors are constant on each of the two shores. Over F_p with p|n it is therefore enough and necessary, for an all-degree decoder in this two-shore model, that |A| not be divisible by p. But taking the sum over all conjugate charts restores the original obstruction: the number binom(n,|A|) is divisible by p when p|n and p∤|A| (Lucas or n binom(n−1,|A|−1)=|A|binom(n,|A|)). Independent labeled local charts cover every filling, yet no symmetric unmarked linear decoder is possible. This is precisely the finite distinction the paper's covering/decoder step suggests testing.

## Tournament, Gilbreath, and absolute-shtuka interpretations
At k=2, oriented complete graph edges are the signed arc space. Its boundary is the vertex excess vector; ker∂ consists of circulation edits. In binary variables this is the XOR parity read of incident edge flips, not a full integer tournament score. The result says that each complete graph has a labeled circulation decomposition, but a relabeling-equivariant one fails at all bad primes p|n. In particular over F₂ this gives an exact odd/even distinction even though the ordinary simplex ranks are known. Higher k repeats it at triangle and tetrahedron face levels, rather than attributing the split to one isolated n=4 pattern.
The parity shadow and integer lift in Gilbreath can be compared via the precise lost multiplier; this does NOT establish prime adjacency, Rule90 closure, or the conjecture. It similarly tells an absolute-shtuka finite chart designer to record the marked denominator valuation rather than infer compatible global reduction from full fiber ranks; it is not an absolute shtuka construction. No set-theoretic forcing conclusion is being claimed for this elementary exterior complex.

## Three precise earlier ideas
- [Integral Frobenius orbit-forest contraction](https://github.com/eliottcassidy2000/math/blob/63d5c908268a05b5e2bac4ccb6f87e284ae10f61/05-knowledge/results/frobenius_minimum_cycle_integral_orbit_contraction.md) obtains a genuine integral contraction by retaining a leaf orbit and named gauge, not cancelling rational characters. Here marking a vertex is the exact repair for lost permutation symmetry.
- [THM-2851 Bockstein carry curvature](https://github.com/eliottcassidy2000/math/blob/63d5c908268a05b5e2bac4ccb6f87e284ae10f61/01-canon/theorems/THM-2851-q3-q11-q7-bockstein-holonomy-and-realization-sidecar.md) shows that split coefficient fields need not supply a compatible marked section. Here the scalar ideal measures the failure without any rational comparison.
- [Quaternion exterior dyadic cutoff](https://github.com/eliottcassidy2000/math/blob/63d5c908268a05b5e2bac4ccb6f87e284ae10f61/research/hardy-tournament-exterior-face-dyadic-connecting-cutoff.md) uses invariant-sum wedging to bound a torsion exponent. The present two-entry coefficient proof shows that for full S_n symmetry the multiplier n is also NECESSARY in every nontrivial degree; no alternative linear equivariant decoder can beat it.

Suggested next tests: remove symmetry from S_n to the actual tournament stabilizer, compute each degree's scalar ideal from orbit incidence rather than full permutation symmetry, and compare its conductor with the original marked tournament metagraph. The full permutation theorem is exact; the stability of a particular tournament's finer quotient is not decided by it.
