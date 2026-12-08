# Recovering proofs from rejected links in the math repo

Source snapshot: [eliottcassidy2000/math at 2ec9cf430](https://github.com/eliottcassidy2000/math/tree/2ec9cf43098e83fdbfbc189779a9725d4e59067e). The [mistakes ledger](https://github.com/eliottcassidy2000/math/blob/2ec9cf43098e83fdbfbc189779a9725d4e59067e/01-canon/MISTAKES.md) has more than a thousand indexed headings; this is a targeted cross-connection pass, not an exhaustive review or a claim of priority. The main result is a proof of the positive-tie spectrum conjecture, even with all ties at one vertex. The remaining sections give exact replacements for rejected implications or refinements of results already in the repo.

## 1. Every positive integer is a Hamiltonian-path count with ties

The [research overview, §14.5](https://github.com/eliottcassidy2000/math/blob/main/06-writeups/research-document-for-mathematicians.md#145-hamiltonian-paths) lists this as open. A tie means both arcs are present. Take the transitive order 1, …, m, v; for j in S add the reverse arc v → j. There is one Hamiltonian path ending at v. If the path leaves v for j, every vertex less than j must occur before v. Each vertex greater than j can independently occur before or after v, and the order within either run is forced. Hence

$$H=1+\sum_{j\in S}2^{m-j}.$$

Encode N−1 in binary. This realizes N with 1+⌈log₂N⌉ vertices and popcount(N−1) ties. On m+1 vertices the construction gives each value from 1 through 2^m exactly once as a choice of S. For N>1 and the stated vertex bound, the top bit gives v → 1, so the digraph is strongly connected: every vertex can reach v, and v can reach every vertex via 1. N=1 uses one vertex. This does not settle the remaining gaps in the ordinary tournament spectrum.

## 2. Repair the failed odd-cycle expansion for positive ties

The same section records that the tournament odd-cycle expansion fails if used unchanged. A positive cycle expansion nevertheless exists:

* A directed cycle using only strict arcs has weight 2 if odd and weight 0 if even.
* A directed cycle using at least one tied pair has weight 1, with **no parity restriction**. A tied digon counts as one cycle.

Then H is the sum over vertex-disjoint cycle collections of the product of their weights, including the empty collection.

Proof: expand the determinant and permanent in [Irving–Omar, Proposition 2](https://arxiv.org/html/2412.10572). Nontrivial cycles from the permanent have weight 1. Nontrivial cycles from the complement determinant have weight (-1)^(length−1). Reverse each of the latter. In a semicomplete digraph the reversed complement consists exactly of the strict arcs, so a strict cycle gets the two contributions above. A tie-using cycle only comes from the permanent. Unused vertices contribute the diagonal 1 of the determinant. Choices are independent across vertex-disjoint cycles.

This also proves the binary result from a different source. In the one-pivot construction every cycle contains v and uses a tie. The cycle beginning v → j can include any subset of vertices above j on its increasing return to v; a return with empty subset is the digon. All cycles meet at v, so there are no two-cycle packings. In general, modulo 2, only collections made entirely of tie-using cycles survive.

## 3. Replace the false half-cube descent with an alternating-group quotient

[THM-1400](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-1400-dsat-is-the-known-diameter-and-the-halfcube-correction.md) correctly rejects parity as a class function for its pin-grid encoding. On the **full labelled orientation cube**, however, parity has a precise transformation law. Set

$$s(T)=\prod_{i<j}\varepsilon_T(i,j),\qquad
\varepsilon_T(i,j)=1\text{ if }i\to j,\ -1\text{ otherwise}.$$

Then s(σT)=sgn(σ)s(T): there is one sign reversal for each inverted pair. Thus every automorphism is even, and each S_n-orbit has exactly one A_n-orbit in each parity sheet for n≥2. An odd permutation interchanges the sheets.

Let the labelled edges be exactly two arc flips. Each parity sheet is a halved cube, and **either sheet modulo A_n** gives the unlabelled two-flip graph. To see surjectivity on edges, lift an unlabelled two-flip move; its two endpoints have the same parity. If necessary, apply a single common odd relabelling to both endpoints. This concerns the full pair-edge cube, not the repo’s pin-grid gauge, and does not assert the resulting quotient is distance-regular.

## 4. Use the overlap and parity corrections together

[THM-1191](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-1191-four-comb-pair-floor-refuted-by-thirteen-adic-ladder.md) refutes a universal four-comb floor. Its overlap formula gives an exact minimization for **every number of combs within this ladder**.

Let the speeds be u·13^(e_i), with e_1<…<e_s, and put λ=−1/13. Apart from the constant baseline, the pair mass is proportional to Σ_(i<j) λ^(e_j−e_i). If we vary a single gap d=e_(k+1)−e_k and hold all others fixed, the varying sum factors as

$$\lambda^d
\left(\sum_{i\le k}\lambda^{e_k-e_i}\right)
\left(\sum_{j>k}\lambda^{e_j-e_{k+1}}\right).$$

Each bracket is positive: its leading 1 exceeds the absolute sum of its tail. Therefore each gap independently minimizes at 1. Consecutive exponents are the unique minimizer up to translation, and the exact minimum is

$$\frac1{49}{s\choose2}+\frac6{49}\sum_{d=1}^{s-1}(s-d)(-1/13)^d.$$

Now use the **correct signed transition**, not its square, from [THM-2254](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-2254-depth-three-odd-step-parity-alias-correction.md). Lump the annular states into bad and good for radius 1/14. The good mass is 6/7, and the centered eigenvalue is λ. For gaps d_i=e_(i+1)−e_i the exact measure of times good for all selected speeds is

$$\frac67\prod_i\frac{6+\lambda^{d_i}}7.$$

This is also minimized at consecutive exponents and there equals (6/7)(11/13)^(s−1). Thus the same spacing rule minimizes pair overlap and all-good measure within the ladder. The latter is a positive measure for every finite ladder. Neither claim extends the extremum outside the ladder.

## 5. Generalize both lonely-runner quotient failures

**Dilation and covering.** The doubled example in [THM-1158](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-1158-invcov-refuted-by-doubled-ap.md) gives a general no-go. Every set of speeds can be made to satisfy literal covering up to Q by multiplying by lcm(2,…,Q). Thus adjoining that covering condition cannot strengthen any universal implication between two dilation-invariant predicates unless the domain is normalized or the rule is changed. Exactly, the obligation “some speed in dW is divisible by q” becomes “some speed in W is divisible by q/gcd(q,d).”

**Finite residue snapshots.** [THM-1131](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-1131-pg213-one-twelfth-gap-refuted.md) shows failure modulo 183. For every modulus L, the primitive two-speed sets {1,2} and {1,2+2L} have identical residues and different exact maxima. For coprime speeds a,b of opposite parity, the maximum is 1/2−1/[2(a+b)]. Indeed, let δ_a=at−i−1/2 and δ_b=bt−j−1/2 for nearest half-integers. Then bδ_a−aδ_b is a half-integer with absolute value at least 1/2. Equality in the bound on max(|δ_a|,|δ_b|) is achieved by choosing i,j by Bézout so this half-integer is ±1/2 and choosing t so the two errors are opposite. This gives the claimed maximum. The failure therefore persists even when the complete labelled residue information is available.

## 6. Put a quantitative end condition on modular rank testing

[The research overview, §12](https://github.com/eliottcassidy2000/math/blob/main/06-writeups/research-document-for-mathematicians.md#12-computational-innovations) rejects rank agreement at two primes as a certificate. It can be replaced with a product criterion that uses even disagreements.

Write r_p for the rank of an integer matrix modulo prime p. Every s×s minor is divisible by p^max(0,s−r_p): its own rank modulo p is at most r_p, and at least s−r_p Smith factors of any nonsingular such minor are divisible by p. If B_s is a valid Hadamard bound on absolute s-minors, then

$$\prod_p p^{\max(0,s-r_p)}>B_s
\quad\Longrightarrow\quad
\operatorname{rank}_{\mathbf Q} A<s.$$

Use distinct primes and a strict inequality. If one modular rank is s−1, this proves rational rank exactly s−1. For a matrix with at most h entries of absolute value ≤1 in each column and all remaining entries zero, B_s=h^(s/2) suffices. This is a standard Smith/Hadamard argument packaged as a stopping criterion; it is not a claim of a new rank theorem.

## 7. Turn the Egyptian-fraction correction into a bounded residue problem

[The research overview, §9.2](https://github.com/eliottcassidy2000/math/blob/main/06-writeups/research-document-for-mathematicians.md#92-egyptian-fraction-splitting) rejects using just one congruence without qualifications. First reduce k/N to lowest terms. In those reduced variables, one congruence **is** sufficient: if d divides N² and d≡−N mod k, then d is a unit mod k and N²/d≡−N mod k automatically. The identity (kb−N)(kc−N)=N² gives the two denominators and the converse.

Write N=∏p_i^(a_i). The exact condition becomes

$$\prod_i p_i^{e_i}\equiv-1\pmod{k},\qquad -a_i\le e_i\le a_i.$$

In particular, for a reduced denominator p^a, the split exists iff the cyclic subgroup generated by p contains −1 and the least absolute exponent producing −1 is ≤a. For k an odd prime this means ord_k(p) is even and a≥ord_k(p)/2. This distinguishes *membership in the subgroup* from *reachability with the exponents supplied by the denominator*. It keeps the correct cyclotomic sign and does not establish a three-unit-fraction conjecture.

## 8. Use monodromy orbit size instead of the full compound-root size

The [cyclotomic route in THM-1710](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-1710-tnc-cyclotomic-refuted-resultant-replaces.md) is false. The repo already has the small-root identity, the orbit nonvanishing argument, and the full compound bound: [THM-2067](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-2067-galois-orbit-product-closes-one-variable-dvdk.md) and [THM-2111](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-2111-effective-compound-root-bound-for-one-variable-constant-terms.md). Combining them sharpens the binomial bound in symmetric cases.

Let f(z)=z^(−M)R(z), with deg R=D=M+N and nonzero endpoint coefficients. Let S₀ be the M small roots of z^M−tR(z), and b the size of the Galois orbit of this **marked subset**, not the number of distinct scalar products. If m is the first power with nonzero constant term, then m≤b.

Proof: write P_S=∏_(z∈S) z. The small-root identity gives P_(S₀)=ct(1+u t^m+…), c,u nonzero. Each other orbit subset contains a large root and hence has P_S of t-adic valuation less than 1. The root Galois group is transitive: z^M−tR(z) is irreducible since it is linear in t with coprime coefficients in C[z]. Therefore every root occurs equally often across the marked orbit. The sum of product valuations is zero, because the product of all roots is a nonzero constant. Consequently

$$Q(t)=\prod_{S\in\operatorname{Orb}(S_0)}(ct-P_S(t))$$

has order exactly m at zero: the marked factor contributes 1+m and all others sum to −1. The monic root equation has coefficients in C[t^(-1)], so the products are integral over C[t^(-1)] and the rational orbit coefficients belong to that integrally closed ring. Thus Q is Laurent polynomial. Its degree at infinity is exactly b: as t grows the roots stay bounded and ct dominates in every factor. Since Q has positive order at zero, it is a polynomial and m≤b. If there were no first return, the marked factor would vanish identically, contradicting the same infinity argument.

For the reciprocal family f(z)=F(z+a/z), a≠0 and deg F=M, the 2M roots are canonically paired by z↔a/z. The small subset takes one root from each pair and so does every conjugate. Therefore m≤2^M, rather than the general binomial(2M,M). For example, M=3 gives 8 instead of 20. This does not prove the sharp bound 2M or a uniform two-moment trinomial resultant.

## 9. Preserve the part of Paley extremality that the score sequence really controls

[THM-135](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-135-paley-not-h-max-p19.md) refutes universal Paley maximization of Hamiltonian paths. A weaker but exact statement follows from scores: the number C of directed triangles is

$$C={n\choose3}-\sum_v{d^+(v)\choose2},$$

since a transitive triple has exactly one vertex with two outgoing arcs in the triple. At odd order, convexity maximizes C precisely on regular tournaments. This does not optimize the higher odd-cycle terms.

There is another statistic fixed within the doubly regular class: the number of **unordered pairs of disjoint directed triangles**. If n=4t+3, a vertex belongs to (2t+1)(t+1) directed triangles; every arc belongs to t+1, by the common-neighbor conditions. Write T_v for the first number and T_e for the second. Inclusion-exclusion gives

$$\#\{\text{disjoint pairs}\}
={C\choose2}-\sum_v{T_v\choose2}+\sum_e{T_e\choose2}.$$

Two distinct triangles share at most two vertices, so this is exact. Any variation of H among doubly regular tournaments must come from other cycle-packing statistics, such as longer cycles or larger collections. This is a scope repair, not a new maximality claim.

## 10. Use marked trace data rather than a numerical match to 7 or 21

The [k-nacci comparison in §8](https://github.com/eliottcassidy2000/math/blob/main/06-writeups/research-document-for-mathematicians.md#8-the-h-spectrum-conjecture) matches certain traces with missing path counts. A trace counts *closed walks*, not the odd simple cycles in the Hamiltonian-path expansion. The exact transfer needs labelled restrictions. For any vertex set S of size k in an ordinary digraph with adjacency matrix A, its number of directed Hamiltonian cycles is

$$\frac1k\sum_{U\subseteq S}(-1)^{k-|U|}\operatorname{Tr}(A[U]^k).$$

Each closed walk of length k whose vertex support is smaller than S is cancelled by inclusion-exclusion. A walk surviving on all k vertices is a simple cycle, counted k times by choice of starting vertex. Keep this number **on each support S**, rather than just the total by length, and you can reconstruct the odd-cycle packing sum for H. This supplies a rigorous trace-to-tournament connection, while leaving the single spectral coincidence with 7 or 21 without a transfer theorem.

## What to carry forward

The constructive bridge is positive ties → weighted cycle packing → a binary spectrum, with no search required. The ordinary-tournament problem remains: find a composition gadget that simulates selected tie effects without silently inserting reverse arcs. On the arithmetic side, the strongest reusable tools here are the marked orbit and the divisibility-versus-minor-size certificate. Both retain precisely the information lost in the refuted shortcuts.
