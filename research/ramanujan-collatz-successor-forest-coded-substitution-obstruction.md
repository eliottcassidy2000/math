# Collatz successor-forest obstruction to coded uniform and nearly uniform substitutions

This is a pointwise ordinary-integer result, extending the finite binary uniform-substitution cutoff and the five-block mixed-prime cancellation to larger hidden alphabets and longer contexts. It applies to either fixed signed shortcut rail T_sigma(x)=x/2 for even x, (3x+sigma)/2 for odd x, sigma=+1 or -1, on positive integers. An orbit that is not eventually periodic has distinct actual integer states. No arbitrary-orbit convergence is asserted.

## 1. Main theorem: the successor graph must be a forest

Let w be a fixed point of a primitive q-uniform substitution on a finite alphabet, q>=2, and let c be a letter-to-binary coding. Suppose that some finite suffix of c(w) is the parity word of a positive integer orbit which is not eventually periodic. Let alpha be the common limiting binary odd density of depth-k substituted blocks (from the Perron--Frobenius theorem), beta=log2(3), gamma=beta alpha-1. Necessarily gamma>0.

For arbitrary positive context lengths r,s and integer J>=1, construct a multigraph from input r-factors starting at hidden positions 0,...,J:
- Group starts i by their NAMED r-factor w[i:i+r].
- Join successive starts i<j in each group by one undirected edge between the s-letter **successor contexts** at positions i+r and j+r.
- Vertices are the actual successor s-contexts. Loops and parallel edges are retained as cycles.

**If J gamma < r+s, this multigraph is a forest.**
Consequently, writing p(r) for the number of hidden r-factors occurring anywhere,
```
gamma >= (r+s)/(p(r)+p(s)-1)   for every r,s>=1.
```
For K hidden symbols take r=s=1:
```
gamma >= 2/(2K-1),  alpha >= (1+2/(2K-1))/log2(3).
```
For K=2, gamma>=2/3 contradicts gamma<=log2(3/2)=0.5849625..., so **no binary uniform fixed point (even with a finite initial shift) can code the parity of a non-eventually-periodic ordinary positive Collatz orbit**. Primitive K=3 needs alpha>=0.883301655..., K=4 needs alpha>=0.811195397.... These are necessary, not sufficient, and do not exclude all larger alphabets.

This theorem includes the independent five-block cancellation as a two-edge successor cycle, but requires no special forced prefix or zero-density census.

## 2. Exact integer proof, also allowing a fixed suffix

Write N=q^k, and let h>=0 be the fixed number of initial coded letters removed before the actual orbit starts. Take N>h. Denote the actual integer at time iN by X_i (inside the i-th block by an offset h in the original word). The positive-orbit log identity is
    log2 x_t = log2 x_0 + beta * (#odds before t) - t
              + sum over odd steps log2(1+sigma/(3x_j)).
Since all x_j distinct positive integers, the absolute carry sum up to time t is O(log(2+t)): the sum of reciprocals is at most the harmonic sum of t distinct positive integers. No parity independence is used. In particular, at finitely many fixed scaled times i,
    log2 X_i = i gamma N+o(N).
The same holds for the output states Y_i=x_((i+r)N-h), with exponent (i+r)gamma N+o(N). For every hidden letter a, the odd count in its substituted block is alpha N+o(N) uniformly (finite alphabet and primitivity). A repeated hidden letter occurs among the first K+1 positions; its actual states share N-h parity bits, so their difference is a nonzero multiple of 2^(N-h). The larger height bound forces gamma>=1/j>0 where j<=K is the second position. Also gamma<=beta-1. This proves exponential dominance of later fixed scaled states over earlier ones.

For an edge of the successor graph corresponding to equal r-factors at i<j, the actual input intervals of length rN-h are identical coded parity words (remove the same h letters from both). Their affine maps have the SAME intercept and the odd coefficient 3^a_e, with a_e=r alpha N+o(N). Dividing their integer difference gives
```
u_e=(X_j-X_i)/2^(rN-h) is a nonzero integer,
Y_j-Y_i=3^a_e u_e.
```
The divisibility follows by subtracting the two affine maps and using the oddness of 3; this is the actual parity-residue assertion, not a statistical one. If two output contexts are the same s-factor, their output states share sN parity bits and are congruent modulo 2^(sN).

Assume a cycle exists in the projected multigraph. Traverse an orientation of the cycle; each edge gets sign epsilon_e in {+1,-1} relative to its chronological direction. For a loop, use its single edge. Cancellation in the successor vertices gives
    sum_e epsilon_e 3^a_e u_e ≡0 mod 2^(sN).
Cancel the common factor 3^amin (invertible mod2^(sN)). Now
    |u_e| <= 2^((J gamma-r)N+o(N)),
    a_e-amin=o(N).
A finite number of edges and the strict inequality J gamma<r+s imply the entire normalized integer has absolute value <2^(sN) at all sufficiently large k. Therefore it is exactly zero. Multiply back the canceled factor to get sum_e epsilon_e(Y_j-Y_i)=0 as an INTEGER equality.

But before projecting, the edges of common input factors form vertex-disjoint chains on the input indices, and hence on output indices (shift by r). Any nonempty subset of a forest's edges has a nonzero signed incidence vector (take a leaf in that subset). Thus the alleged zero sum has a nonzero coefficient at some largest output index. Its exponentially larger height dominates all smaller-index terms for large k. Contradiction.

There are at least J+1-p(r) edges and at most p(s) vertices, so J=p(r)+p(s)-1 guarantees a multigraph cycle. This proves the claimed two-context complexity inequality. The strict forest threshold is essential; no conclusion is asserted at its equality boundary.

## 3. Nonprimitive binary case and projected-depth simplification

The common-density condition is all the proof uses from primitivity. For a binary uniform substitution with a nonconstant fixed point, consider its 2x2 transition digraph. If irreducible but imprimitive, the only possibility swaps the two letters in pure powers; neither starting letter is prolongable, so there is no fixed point. If reducible, a nonconstant fixed point requires a unique absorbing letter, whose pure q-th power substitutes to itself; the other letter must give positive mass to the absorbing one. Both depth-k blocks converge in density to the absorbing letter. (If both letters are separately absorbing, the fixed points are constant.) Hence the same forest argument applies to all binary uniform substitutions, including coded complements. Constant or eventually periodic parity already forces eventual periodicity of the actual orbit by congruence of two states at every future parity length.

For a larger hidden alphabet: at each depth k identify two letters if their complete coded depth-k words coincide. If some equivalence partition recurs infinitely often, restrict to that subsequence of depths and take the associated quotient word and its context complexities in the forest theorem. No monotonicity of these depth partitions is assumed. Thus a putative primitive coded orbit must eventually have at least three different coded depth blocks, and every recurrent quotient must satisfy the same complexity lower bound. A finite coding can hide a large alphabet but cannot bypass this requirement through a repeatedly binary block bank.

## 4. Nonuniform primitive extension: balanced lengths are excluded as well

Let a primitive nonerasing substitution have Perron growth scale N_k=lambda^k, lambda>1. Let L_a>0 be its asymptotic depth-k length weights, so each letter a expands to L_a N_k+o(N_k) coded symbols with common limiting odd density alpha. Define t_i=sum_{j<i} L_(w_j). For a word factor e let ell_e be the sum of its letter weights. In the same successor graph, an input edge for an equal factor at i<j has parity length ell_e N_k+o(N_k), odd exponent alpha ell_e N_k+o(N_k), and input height bounded by 2^(gamma t_j N_k+o(N_k)). A fixed suffix deletes only a bounded number of parity steps. Let ell_min be the minimum input-factor weight over a projected cycle, and S_min the minimum successor-factor weight on the cycle. The same normalized integer proof works whenever
```
gamma * max_e(t_j + ell_e - ell_min) < ell_min + S_min.
```
Indeed cancel the minimum actual odd exponent (asymptotic to alpha ell_min N_k); the log bound on a normalized term is gamma t_j - ell_e + beta alpha (ell_e-ell_min) = gamma(t_j+ell_e)-(1+gamma)ell_min, in units N_k. The output context congruence has at least S_min N_k+o(N_k) bits. Distinct physical output times are again exponentially separated. Gamma>0 follows as before from two occurrences of a hidden letter.

This yields a concrete additional **binary nonuniform** exclusion. Normalize the shorter asymptotic letter length to 1, the other to R>=1, and put g=log2(3/2). If
    R < 1/g - 1/2 = 1.209511...,
no primitive binary substitution fixed point or tail can give a nonperiodic positive orbit. In particular the exact rational ratio R<=6/5 is excluded (3^17<2^27 implies g<10/17).

Proof: take first four hidden inputs and r=s=1. The graph must contain a cycle by edge count. The first two letters cannot coincide, because their equal first full blocks would require gamma>=1. There are three possible multiplicity profiles on the first four:
- two of each: total weight 2+2R. Then max(t_j+ell_e-ell_min)<=1+2R and RHS>=2, giving g(1+2R)<2 by hypothesis.
- three long, one short: every repeated edge has long input, ell_min=R. Then max<=1+2R and RHS>=R+1, which is strictly larger than g(1+2R) in the stated ratio range.
- three short, one long: every repeated edge has short input. Max<=2+R and RHS>=2, which again exceeds g(2+R) in the range.
These exhaust the nonconstant first four. This result is independent of a binary prefix search and genuinely extends beyond uniform image lengths. More general weighted prefixes can be tested by the displayed cycle inequality; this does not exclude arbitrarily unbalanced substitutions.

## 5. Finite physical height gate

Even without substitution, suppose an actual finite Collatz trajectory has a cycle in the projected graph built from repeated equal-length macro factors: N shortcut steps per macro, input context length r, successor context length s, input starts no later than J. Let A_gap be the difference between largest and smallest odd counts in the cycle's input blocks; b0 number of its edges. If the signed sum of output differences is nonzero, common-prime cancellation implies the normalized integer has absolute value >=2^(sN). Since on the positive or negative rail x_t+1 <= (x_start+1)(3/2)^t, this forces
    log2(x_start+1) >= (r+s-J g)N - beta A_gap - log2(b0).
A nonzero signed sum is guaranteed, for example, if successive macro output heights dominate all earlier ones by a factor greater than the number of cycle edges times two. For uniform-substitution macro heights the exponential dominance above ensures it automatically for large N. For a start shifted t ordinary steps from a fixed seed, subtract g t from the exponent budget. This is a named cycle gate for arbitrary finite orbit sections; it does not claim every orbit contains such a pattern.

## 6. Historical synthesis and checks

The combinatorial pigeonhole is exact: for each of all 32 binary words of length five, the graph from its first four single-letter inputs has a projected cycle. An audit classifies (edges, redundant edges in a spanning forest) with counts (3,3):2; (2,2):4; (2,1):24; (3,2):2. This is a small check of the multigraph convention, not a finite-orbit proof.

- [Height-factor repetition and morphic parity obstructions](https://github.com/eliottcassidy2000/math/blob/9cef0529b2e80e13b6c82c100a6d0f3d687dea1d/research/hadamard-collatz-height-factor-repetition-morphic-parity-obstructions.md): the one-context inequality gamma>=r/p(r) and direct least-counterexample morphism exclusion were already established. Here the second context and integer carry cycle gain the -1 in the denominator and remove the binary uniform cutoff even when the orbit is not least. The weighted nonuniform result is additional.
- [Signed orbit sparsity and carry summability](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-collatz-explicit-orbit-sparsity-summable-carry-and-entropy-fence.md) gives stronger estimates than needed here; the elementary harmonic bound suffices to prove the scaled-height law.
- [Five-block shifted height obstruction](https://github.com/eliottcassidy2000/each-problem/commit/986ea624a46b8fdb478402275c3fc0b6ed8a329b) uses the specific ABBAA cycle; this theorem identifies exactly the graph circuit enabling the same mixed 2/3 cancellation without requiring that pattern.
- [Earlier marked orbit entropy](https://github.com/eliottcassidy2000/math/blob/main/research/ramanujan_collatz_persistent_table_orbit_entropy_0629.md) retains actual distinct heights and not independent parity samples. [Mixed-radix joint circuit](https://github.com/eliottcassidy2000/math/commit/719c1252cd274492f40dc24a6aba4bfc7402cac0) provides a structural contrast: a cyclic CRT register allows exact all-proper marginal agreement but a global compatibility defect. Here projected cycle congruences plus actual integer height make the cycle impossible.

No general automatic-sequence exclusion, nonuniform large-ratio exclusion, or proof of unrestricted Collatz is claimed.

## 7. Arbitrarily large hidden alphabets with a single varying substitution column

There is a useful all-size class not requiring primitive substitution or Perron theory. Let sigma be q-uniform on any finite hidden alphabet and suppose its images agree at q-1 fixed positions, with only one column allowed to vary among letters. In a fixed point, the depth-k words sigma^k(a) then differ at at most ONE physical position: prove by induction, since every common column gives an identical depth-(k-1) block and the sole varying column contributes at most one disagreement by the inductive hypothesis. After any binary letter coding there are at most two distinct words in the entire depth-k bank, and their odd counts differ by at most one.

Choose an infinite subsequence of depths on which the finite partition into identical coded words is fixed, and their common odd frequency converges to alpha (compactness of [0,1]; their frequency difference is <=1/q^k). The successor-forest proof uses only these block facts, not primitivity. Repeated contextual types force gamma>0; actual macro heights obey the same scaled log law on the subsequence. Apply K<=2 to the quotient bank, obtaining gamma>=2/3, impossible. This excludes such single-varying-column uniform substitutions on arbitrarily large hidden alphabets, including finite parity suffixes. More generally, ANY uniform block presentation of an actual orbit having at most two coded depth words at infinitely many depths and asymptotically common odd frequency is excluded, regardless of hidden alphabet size.

The combinatorial condition is strictly about identical coded blocks. Equal symbol frequencies or a small Hamming difference in many named positions is not enough for the mixed 2/3 cancellation. At larger visible banks, the forest inequality can be applied to local input/successor context counts: for J gamma<r+s, the numbers of distinct input r-contexts and successor s-contexts among those J+1 starts must sum to at least J+2. A global iid run estimate does not force violation. This gives a concrete response to the named repeated-block challenge while leaving general automatic parity unresolved.