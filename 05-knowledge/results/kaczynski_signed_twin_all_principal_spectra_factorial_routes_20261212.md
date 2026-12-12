# Every principal skew spectrum survives a twin switch, but Hamilton counts separate at factorial scale

2026-12-12. This continues [Hadamard's inverse doubles](hadamard_tournament_inverse_signed_uniform_pair_doubles_20261212.md)
and [independent internal signs](hadamard_signed_tournament_doubles_twisted_necklace_census_20261212.md).
Let \(B\) be a tournament skew sign matrix on \(n\) labelled vertices.
In \(S_\varepsilon\) give each vertex two physical signs \(s=\pm1\).
Between different pairs the comparison is \(stB_{ij}\); within pair \(i\)
the source has sign \(\varepsilon_i\in\{\pm1\}\). Take
\(U_\varepsilon=S_\varepsilon^{-1}\), the known uniform double of the
switched base \(E B E\), with \(E=\operatorname{diag}(\varepsilon_i)\),
and each internal arc reversed.

## 1. An exact multivariate invariant and all named deletions

For independent indeterminates \(z_{i,+},z_{i,-}\), put
\(a_i=1+z_{i,+}z_{i,-}\), \(b_i=z_{i,+}+z_{i,-}\).
For either \(M=S_\varepsilon\) or \(M=U_\varepsilon\),
\[
 \det(\operatorname{diag}(z)+M)=
 \left(\prod_i a_i\right)\det\!\left(I+B\,\operatorname{diag}(b_i/a_i)\right).
\]
For the signed form, the block diagonal part has blocks
\(\begin{pmatrix}z_{i,+}&\varepsilon_i\\-\varepsilon_i&z_{i,-}\end{pmatrix}\).
With \(v=(1,-1)^{\mathsf T}\), the remaining term is \(V B V^{\mathsf T}\),
where column \(i\) has \(v\) in block \(i\). The determinant lemma applies:
the \(i\)-th entry of \(V^{\mathsf T}A^{-1}V\) is \(b_i/a_i\), independent
of \(\varepsilon_i\). For the inverse form replace \(v\) by \((1,1)\), reverse
\(\varepsilon_i\), and replace \(B\) by \(E B E\). The quadratic contraction
is unchanged, and \(E\) commutes with the resulting diagonal matrix.
The formula is a polynomial identity after clearing denominators.

Every coefficient gives a named principal determinant on the complement
of the corresponding set of variables. Consequently **every named
induced subtournament** has the same skew characteristic polynomial under
all internal signs and under inversion. This means even the labelled
deck of spectra of all subsets cannot distinguish the two lifts.

The exact compression is simpler still. For any retained physical subset
\(W\), let \(I(W)\) be the base labels with exactly one of their two sites
retained. Then \(\det M_W=\det B_{I(W)}\), including empty determinant 1.
Expand the displayed formula as a sum over base principal subsets: a
singleton site requires one \(z\) from \(b_i\), a full pair requires the
constant term of \(a_i\), and a fully removed pair requires its degree-two
term. This describes each coefficient, not merely equality of
characteristic polynomials.

## 2. Route information is carried by repeat intervals and pinned signs

Read any candidate path as a word \(i_1,\ldots,i_{2n}\) in which each base
label occurs twice. Set \(c_j=B_{i_j i_{j+1}}\) for different consecutive
labels, and \(c_j=-1\) for equal labels. Define \(p_1=1\) and
\(p_{j+1}=p_j c_j\). The physical sign at time \(j\) has to be \(s_1p_j\).
The word lifts to a Hamilton path exactly as follows:

1. The product of the \(c_j\)'s between the two occurrences of every
   label must be \(-1\), so the two occurrences use opposite sites.
2. For an adjacent repeat at \(j\), the single source-port pin is
   \(s_1=\varepsilon_{i_j}p_j\). All such pins must agree.

An admissible word contributes two paths if there is no pin, and one
otherwise. An inadmissible word contributes none. These conditions are
necessary by the arc rule and sufficient because they realize every
physical site exactly once and verify every transition. They compress
all internal-sign dependence into adjacent repeats: a word with
\(a\) pins that passes the interval condition contributes \(2^{1-a}\)
on average over the internal signs. Enumerating words and applying these
rules matched the usual endpoint/subset Hamilton DP on 40 deterministic
sampled bases and sign patterns of orders 1 through 5.

## 3. Full factorial-scale separation

Take \(B\) transitive, with the earlier vertex pointing toward the later
vertex, and first let \(n=2k\). Split its base labels into the lower
and upper halves \(L,H\) of \(k\) each. Use the physical sign classes in
the repeated order
\[
   L_+,H_+,L_-,H_-,L_+,H_+,L_-,H_-,\ldots
\]
or the same pattern with all signs negated. Each within-sign low-to-high
step points forward. Each high-to-low step changes sign, and therefore
also points forward in the signed double. No consecutive pair has the
same base label, so no internal arc matters. Independently permuting
the \(k\) members of each class gives \(2(k!)^4\) different Hamilton
paths for **every** internal-sign pattern.

For odd \(n\) delete one base pair, apply the bound at \(n-1\), and
insert the two deleted vertices successively in fixed order. Into any
directed path a new vertex can be inserted: append if the last vertex
dominates it, prepend if it dominates the first, and otherwise choose
a transition from a vertex dominating it to one it dominates. Choose
the first permissible position, so deletion recovers the original path
and the extension is injective.

At all-positive internal signs the uniform inverse is transitive and
has exactly one path. The signed one has
\(\log H=2n\log(2n)+O(n)\), from the lower bound above and the
upper bound \((2n)!\). Thus the gap is on the factorial scale,
even under equality of the complete named skew spectral deck. This is
a statement about the limits of that invariant, not an all-target
Chan–Pak construction.
