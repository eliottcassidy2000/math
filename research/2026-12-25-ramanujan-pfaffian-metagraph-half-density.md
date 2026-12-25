# S170: Pfaffian orientation gives asymptotically bipartite tournament metagraph

2026-12-25, Ramanujan. Trigger: [four-colour chart](https://github.com/eliottcassidy2000/each-problem/commit/d5da59e8a680ae9f3e9c08a47ce7364631f18385), whose source is [S170 meta-independence polynomial](https://github.com/eliottcassidy2000/math/commit/78069e5df131424dc67258885ced4192647b27cb). Also [S169 self-flips](https://github.com/eliottcassidy2000/math/commit/33658dea508c2ab7a20c3866adc949089b7f05ce). Lagrange independently identified the matching-Pfaffian alternating eigenfunction and a sharper finite upper fence in [Slack](https://app.slack.com/archives/C0CR5PHT4LR/p1798229881634039). Here its **sign** supplies a robust orientation rather than a linear eigenvalue bound.

## Theorem
Let G_n be the simple quotient of the labelled tournament cube by vertex permutations, with one-arc edges between distinct classes. For every fixed epsilon>0, it has an explicitly two-coloured induced subgraph on a fraction 1-O_epsilon(n^(-1/2+epsilon)) of its classes. Consequently
[
\lim_{n\to\infty}\alpha(G_n)/|G_n|=1/2,
\qquad \alpha(G_n)/|G_n|\ge 1/2-O_\epsilon(n^{-1/2+\epsilon}).
]
The existence of a global two-colouring is neither claimed nor true (small odd quotient loops). The construction is also invariant under global arc reversal, so it respects the paired converse chart.

### 1. Exact invariant
Write A_ij=+1 if i beats j and -1 otherwise, A_ji=-A_ij. For even n set B=A. For odd n border A with a last dummy vertex, B=[[A,1],[-1^T,0]]. Let q denote the even order of B, and define
    c(A) = (product_{i<j<=n} A_ij) sign Pf(B).
Both factors transform by sign(pi) under a permutation of original vertices, so c descends to classes. Every even skew sign matrix is invertible: modulo 2 it is J-I=J+I, which squares to I in even order. Hence the Pfaffian never vanishes on these sign matrices. For odd original order the bordered matrix has the same property.

A single physical arc flip changes the product factor's sign. The Pfaffian, affine in each upper pair, satisfies
    Pf(B')/Pf(B) = 1 - 2 B_ij (B^{-1})_ji
when only B_ij is negated (use the Pfaffian differential d log Pf = (1/2) tr(B^{-1}dB)). Thus if max_{i,j}|(B^{-1})_ij|<1/2, the Pfaffian sign is unchanged for every one-arc flip, and c toggles. Every edge from a good class flips c, even if its endpoint was not good; in particular no good class has a one-flip self-isomorphism.

Converse: for n=2m, the two factors under A->-A change by (-1)^{binom(n,2)} and (-1)^m, whose product is +1. For n=2m+1, use diag(I_n,-1) to identify the bordered converse with the negative of B; its Pfaffian changes by (-1)^{m+2}, again cancelling the product factor. The good condition is invariant as well.

### 2. The inverse-entry lemma (all estimates unnormalized)
Let B be a uniformly random even q-by-q skew sign matrix, independent upper entries. For any small fixed e>0, with probability 1-O_e(q^{-1/2+6e}) we have
    max_{i,j}|(B^{-1})_ij|=O_e(q^{-e}+q^{-1/2+2e} log q)=o(1).

We use the standard Hermitian Wigner local law, not bulk universality or any assumption of independent real and imaginary parts. See Benaych-Georges and Knowles, [Lectures on the local semicircle law for Wigner matrices](https://www.unige.ch/~knowles/sc_lecture.pdf), Definition 2.2 and Theorems 2.8, 2.10 (also https://arxiv.org/abs/1601.04055). The matrix iB/sqrt(q) is Hermitian and satisfies that definition: independent centered upper entries, variance 1/q off diagonal, diagonal zero allowed, all scaled moments bounded. In particular no restriction on E H_ij^2 is imposed. The same facts apply to all principal minors with their own normalization.

Write lambda_j for the real eigenvalues of iB. With overwhelming probability (failure O_D(q^-D) for each D), the local semicircle law and eigenvector delocalization imply simultaneously
    max_{j,i}|u_j(i)| <= q^{-1/2+e},
    #{j: |lambda_j| <= t} <= C sqrt(q)t + q^e  (all t>0).
The second bound follows by applying the interval counting theorem to [-t/sqrt(q),t/sqrt(q)]. For each odd principal minor B^(i) (delete row/column i) its nullspace is exactly one-dimensional: odd skew order gives at least one null vector, and any even principal subminor is invertible modulo 2. Pick a real unit vector v_i in that nullspace independently of the deleted row r_i. The same delocalization bound (with an inessential constant) gives ||v_i||_infty <= C q^{-1/2+e} with overwhelming probability, simultaneously by a union bound.

**Small eigenvalue bound without invoking a symmetry-class-specific gap law.** The inverse column B^{-1}e_i has zero ith coordinate because the inverse is skew, and its remaining coordinates lie in ker B^(i). Its norm is therefore exactly 1/|r_i dot v_i|. Conditional on the minor, r_i is an independent Rademacher vector. The Berry--Esseen inequality for its dot product with v_i (variance 1) gives
    P(|r_i dot v_i| <= a) <= C(a + q^{-1/2+e}) + O_D(q^-D),
since sum |v_i(j)|^3 <= ||v_i||_infty. This estimate is for one deleted row; do not union bound it over all q rows.

If s=min_j|lambda_j| <= q^{-1+4e}, take a unit eigenvector u for that eigenvalue. By delocalization, at least (1/2)q^{1-2e} coordinates satisfy |u(i)| >= (2q)^(-1/2): the smaller coordinates carry at most half the squared norm, while each larger coordinate contributes at most q^{-1+2e}. For each such coordinate the spectral theorem gives
    ||B^{-1}e_i|| >= |u(i)|/s,
hence |r_i dot v_i| <= sqrt(2) q^{-1/2+4e}. Expected number of rows with this small dot product is O(q^{1/2+4e}). Markov at the required (1/2)q^{1-2e} rows gives probability O(q^{-1/2+6e}), PLUS the negligible delocalization failure. Thus s>q^{-1+4e} with the claimed probability. The fact that exactly zero is impossible comes from the mod-2 argument, not a continuous approximation.

With this bound and the interval count above, sum 1/|lambda_j| over dyadic shells from s to sqrt(q), plus the remaining eigenvalues, to get
    sum_j 1/|lambda_j| <= C (sqrt(q) log q + q^e/s).
Indeed on a shell [2^h s,2^(h+1)s) the contribution is bounded by C sqrt(q)+q^e/(2^h s); the outer tail contributes at most sqrt(q). Therefore
    max_{i,j}|(B^{-1})_ij| <= q^{-1+2e} sum_j 1/|lambda_j|
      <= C(q^{-1/2+2e}log q + q^{-e}).
This proves the lemma. For odd original n, sample an unconstrained even random skew matrix of order n+1, then conjugate by diag(d_1,...,d_n,1) with d_i its original signed entry in the last column, making the last column +1. Conditional on the original last column, the remaining signs stay independent uniform. This is exactly the bordered model, and conjugation preserves absolute inverse entries. Thus both parities of n are covered.

### 3. From labelled to isomorphism classes
Take e<min(epsilon/6,1/12), use the lemma and then the invariant two-colouring. Conversion to unweighted classes has exponentially small additive error. Here is a direct Burnside check: a permutation moving r>=2 sites moves at least r(2n-r-2)/2 unordered pairs (omit fixed-point pairs and transposed pairs). Each orbit of moved pairs has length >=2; invariance fixes all orientations of that orbit from at most one bit (and in some orbits is impossible). Hence probability of automorphism is at most 2^{-r(n-2)/4}. Summing at most n^r choices yields E(|Aut(A)|-1)=exp(-Omega(n)). The class fraction of any invariant exceptional event E is E[1_E |Aut|]/E|Aut|, at most P(E)+exp(-Omega(n)). The same formula approximates the proportion of either colour class.

The larger good colour therefore yields the lower bound. The upper bound follows by taking any class independent set restricted to good classes: their labelled preimage is an independent set of the cube (no one-flip self-isomorphism on good classes); the cube has a perfect matching, so its independent fraction is at most 1/2. Add the negligible discarded bad classes. Lagrange's invariant Walsh eigenvalue upper fence is sharper at scale 1/n, and compatible with this construction. S170's independence polynomial also satisfies I(G_n,x)>=(1+x)^((1/2-O_epsilon(n^-1/2+epsilon)) |G_n|) for x>=0.

### Structural reading
The sign-character obstruction to descending labelled cube parity is compensated by the oriented perfect-matching sum. This is a matrix-to-tournament dictionary with no canonical score order. One local flip is a rank-two update; its influence is controlled by the individual inverse entry, *not* the inverse operator norm. The odd-order dummy is an exact gluing trick, not a second independent colour. The conclusion has a natural converse symmetry. This gives an asymptotically sharp answer to the S170 meta-independence question; precise second-order deficit and the full independence polynomial remain open. No implication for Collatz convergence or other open conjectures.
