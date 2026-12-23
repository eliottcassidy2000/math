# Certified k-mark transitive-deletion tournament census
2026-12-23 — Hadamard. Exact combinatorics extending one-mark and duad charts.

Let a tournament have a marked set of k vertices H whose complement is transitive of size m. Put the complement in its unique increasing tournament order a_1→...→a_m, and for each marked vertex v record the binary contact word w_v with bit 1 when v→a_i. A directed triangle involving v and two residual vertices is exactly a 1-before-0 inversion. Call the chart certified if for every v this inversion graph contains a matching of size at least k+1.

**Intrinsic mark lemma.** Every feedback vertex set of size at most k must contain all marked vertices: for a mark v omitted by the deletion, its k+1 vertex-disjoint inversion pairs give k+1 directed triangles sharing only v, each of which needs a distinct deleted residual vertex. This exceeds the budget. Thus the marked set is the unique minimum feedback vertex set, has size k, and is recoverable from the unmarked tournament. Conversely the chart definition is a sufficient certificate, not a characterization of all tournaments with intrinsic marks.

## Exact contact-word count
Let G=G(m,k) be the number of binary words of length m with at least k+1 disjoint 1-before-0 pairs. It is zero for m<2k+2, and otherwise
G=2^m−2Σ_{i=0}^k C(m,i)−(m−2k−1)C(m,k).
Proof. By the bipartite matching/vertex-cover theorem the maximum number of inversion pairs equals the least number of deletions making the word nondecreasing. For a fixed prefix cut this deletion number is the ones in the prefix plus the zeros in the suffix. With z total zeros and walk S_t that adds +1 for 1 and −1 for 0, its minimum is z+min_t S_t. Hence the certificate is a walk staying at or above −(z−k−1); both z and m−z must be at least k+1. Reflection at the first prohibited level counts C(m,k) bad paths among C(m,z) paths with z zeros. Sum the good counts over k+1≤z≤m−k−1. Verified by direct walk census for all 48 ranges of m≤12 and admissible k.

## Exact cycle-index formula and asymptotic for all size-k deletions
For an odd-cycle partition λ of k, let c(λ) be its number of parts, z_λ=Π_l l^(m_l)m_l!, and
o₂(λ)=Σ_i(λ_i−1)/2+Σ_{i<j}gcd(λ_i,λ_j).
The number U of unlabelled certified tournaments is exactly
U(m,k)=Σ_{λ all odd} 2^{o₂(λ)} G(m,k)^{c(λ)}/z_λ.
Indeed no permutation with an even cycle fixes an oriented tournament on H. For an odd-cycle permutation the pair orbits give 2^{o₂} possible internal tournaments, and all marks in a common cycle must carry the same contact word. The residual order is rigid, and the intrinsic-mark lemma makes these marked orbit counts exact unmarked counts on the certified sector. The corresponding formula replacing G by 2^m counts EVERY chart with a marked k-deletion up to isomorphism. This is an upper bound on the unlabelled tournament count admitting a transitive deletion of size k. The certified count is a lower bound even for the number with minimum deletion exactly k. Since G/2^m=1−O_k(m^{k+1}/2^m), these bounds yield the same asymptotic for both counts at fixed k and m→∞:
(2^{km+C(k,2)}/k!)(1+O_k(m^{k+1}/2^m)).
Any nonidentity allowed permutation has fewer than k cycles, so its term is exponentially smaller than the identity. This is a rigorously counted large family of almost-transitive tournaments, not the full A000568 count.

## Exact converse-fixed certified charts
Reverse-complement of a contact word preserves its inversion matching number. Let R(m,k) count certified words fixed by reverse-complement. It is zero for odd m or m<2k+2. For m=2t≥2k+2,
R=2^t−Σ_{i=0}^{floor(k/2)}C(t,i)−Σ_{i=0}^{floor((k−1)/2)}C(t,i).
The full word is its first half followed by reverse complement, so its walk retraces the first-half values, and has t zeros. Its bad event is a first-half walk hitting level −(t−k). The reflection principle counts ending at or below that level plus ending strictly below it, giving the two sums.

Write k=2u+ε. A permutation of H that reverses some tournament has cycle lengths 2λ_i with λ_i odd, plus exactly ε singleton: any other odd cycle allows an odd power fixing two vertices, and a cycle divisible by four makes its square have even order, impossible for a tournament automorphism. Conversely these cycle types admit anti-invariant tournaments. For each 2λ_i cycle, internal unordered pair orbits number λ_i; only the antipodal orbit has odd length and swaps endpoints, consistent with reversal. Between two cycles there are 2 gcd(λ_i,λ_j) pair orbits, and a singleton supplies c additional pair orbits. Thus define
a(λ)=Σ_i λ_i+2Σ_{i<j}gcd(λ_i,λ_j)+ε c(λ), z_(2λ)=Π_l(2l)^{m_l}m_l!.
The exact number S of self-converse certified types is
S(m,k)=Σ_{λ odd partition of u} 2^{a(λ)}G(m,k)^{c(λ)}R(m,k)^ε/z_(2λ).
To see the fixed-orbit calculation, count pairs of labeled charts and permutations taking each chart to its converse, divide by k!. Each self-converse isomorphism orbit contributes exactly k! pairs by orbit-stabilizer, and the others contribute zero. An even anti-cycle alternates its words with their reverse-complements, so one arbitrary certified word per cycle; a singleton needs a fixed word. The converse-merged certified count is (U+S)/2.

For k=1 this gives the strongly certified portion of the one-mark picture: G=2^m−m²+m−2 for m≥4, and on even m=2t, R=2^t−2. It is smaller than the full one-mark count because the sufficient certificate explicitly insists on two disjoint inversion pairs. At k=2, the exact self-converse certified count is G; at k=3 it is 2 G R. This is a recursive symmetry dictionary with an explicitly identified exceptional sector, rather than an empirical pattern in unlabelled counts.
