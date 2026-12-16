# An exact tournament trace encoding of RH, and its Witt carry budget

The [Le Blanc preprint](https://maithindustries.slack.com/files/U0CQYJ5AA2Z/F0CT6JBHH4M/2612.02867v1), §§1–3, uses the eñe product to multiply Witt ghosts, then couples a prime-excess upper bound with a digit/carry lower bound. This note transfers the ghost and carry layers to tournaments. It does not validate the proposed tensor height comparison in §4 and Appendices A–C, or prove RH.

## 1. An RH-equivalent family of marked tournament reads

Let A(x)=Σ_(p≤x)(x−p) log p. For each integer n≥2, attach one disjoint directed triangle to each prime p≤n. Complete the resulting digraph to a tournament arbitrarily. Keep the triangles marked, and let M be the weighted adjacency matrix of **only** the marked arcs, with arc weights 1,1,(n−p)log p on the p-triangle. Unmarked arcs have weight zero for this read. Then
    tr(M³)/3 = A(n).
There are 3π(n) vertices. No Hamiltonian-path assumption or labels from the conjecture enter the construction. The weights are exact symbolic integer multiples of log p; this is not an unweighted tournament statistic. The primes are constructed by a sieve and the only additional labels are the gaps n−p.

**Equivalence.** RH holds iff for every ε>0 these marked tournaments satisfy
    |tr(M³)−3n²/2| = O_ε(n^(3/2+ε)).
Under RH use the standard explicit-formula bound θ(x)=x+O(sqrt(x)log² x): the analogous ψ bound differs by prime powers contributing O(sqrt(x)log² x). Integration proves the trace bound. For the converse, A is linear on every unit interval, so the bound at integers extends to all real x≥1 (linear interpolation of x²/2 has bounded error). For Re(s)>1, direct integration yields
    s(s+1) ∫₁^∞ A(x)x^(−s−2) dx = Σ_p (log p)p^(−s).
Subtracting x²/2 leaves a transform holomorphic for Re(s)>1/2 by the assumed bound and locally uniform convergence. The main term contributes only a pole at 1 there. The omitted prime powers in −ζ'/ζ have an absolutely and locally uniformly convergent sum for Re(s)>1/2, so any zeta zero there would give a pole. Functional symmetry then gives RH. This establishes a two-sided trace criterion, independently of any claimed eventual one-sided filter.

The bottleneck is now explicit: fixed triangle masks make the construction linear in prime contributions, so this read alone supplies no cancellation mechanism. Any proof via composition must supply a new uniform estimate for that graph family, not just identity of encodings.

## 2. The eñe transfer and the exact loss in the ghost quotient

For arbitrary square weight matrices U,V over a commutative ring put F_U(t)=det(I−tU). The standard cycle determinant gives
    F_(U⊕V) = F_U F_V,
    F_(U⊗V) = F_U ⋆ F_V,
    −t F'_U/F_U = Σ_(j≥1) tr(U^j)t^j.
The second identity follows over the universal integer coefficient ring by checking complex eigenvalues and specializing. Thus ordered joins with cross arcs masked give Witt addition; tensoring walk operators gives eñe multiplication. A tensor of general oriented loopless masked matrices here is again oriented loopless and hence admits a tournament completion. These identities use the edge mask and do not assert that arbitrary tournament adjacency matrices are closed under tensor product.

Fix precision R=Z/p^k and truncate at degree D. In any commutative ring, every F in 1+tR[t]/t^(D+1) has a unique successive factorization
    F=∏_(j=1)^D (1−a_j t^j),
obtained by peeling off the residual coefficient at the next degree. The additive ghost report has all entries zero iff j a_j=0 for each j≤D. Indeed its n-th coefficient is Σ_(j|n) j a_j^(n/j); a vanished j a_j contributes nothing at any multiple of j. Induct on n to get the converse. Two input series have the same ghost report exactly when their quotient lies in this kernel.

Hence every attainable ghost report hides exactly
    p^(Σ_(j≤D) min(k,v_p(j))) = p^(Σ_(h=1)^k floor(D/p^h))
different coefficient strings. Before degree p the report is injective; at degree p there are exactly p possibilities in the first lost coordinate. Its difference is divisible by p^(k−1), so precisely one additional p-ary digit is needed once the common part has been fixed. The count is sharp for any prime and any finite truncation. Taking D=p² and k=2 gives p+2 lost p-ary digits, not merely two ghost indices: repeated multiples of p matter. This does not contradict the paper's two special correction ghosts, which are chosen for a local slope rather than to reconstruct an arbitrary series.

## 3. A physical tournament for the entire carry kernel

To avoid loops and forbidden directed 2-cycles, stretch each degree j to 3j. A marked cycle on 3j vertices with one arc of weight a_j and the rest of weight 1 has determinant 1−a_j z^(3j). Use a disjoint such cycle for each j and complete to a tournament. Read its **compressed** coefficients in t=z³. For p≠3 this is also a faithful rescaling of the ghost subsequence in the z variable by dividing its entries at multiples of 3 by 3; for p=3 differentiate in t, not in z. Equivalently use the return map on one phase of the 3-color clock. Differentiating after forgetting that phase kills every trace mod 3, an extra artificial loss distinct from a genuine p-divisible Witt carry.

At p=3 and k=1, a single 9-cycle and its 3-step return map have compressed determinant 1−t³. Its compressed ghosts all vanish, but the degree-three coefficient is −1. This is a literal marked tournament version of the first transverse carry in §1.1. It differs from the [mod-9 Sudoku ghost](https://github.com/eliottcassidy2000/math/blob/32c2eb476541351f55404b50e60e895b71703734/research/sudoku-mod9-polynomial-shadow-and-exact-separator.md): Sudoku loses a high-digit second moment; the Witt ghost loses a coefficient because a full cyclic orbit contributes a multiple of p. In both cases the correct repair keeps a named residue or coefficient rather than adding more reports that factor through the same quotient.
