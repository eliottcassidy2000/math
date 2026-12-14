# Coherent marked tournament towers can hide every principal Frobenius unit

This is a dyadic integral comparison test, not absolute descent or a proof of Chan–Pak. It turns a one-block Rule 90 analogue into an all-precision construction while keeping the same mark across reductions.

Let \(A=W(\mathbf F_{2^e})\), \(e\ge2\), let \(\phi\) be Witt Frobenius, and put \(U_i=1+2^i A\). Fix \(\zeta\) the Teichmüller lift of an element of degree \(e\) over \(\mathbf F_2\). Mark a Hamilton path \(P\) by a nonnegative integer \(m(P)\). Use the two outputs \(H=\#\{P\}\) and \(u=\sum_P\zeta^{m(P)}\). Include the marked comparison \(C(u)=u^2/\phi(u)\).

**Theorem.** Given an arbitrary odd \(\alpha\in\mathbf Z_2^\times\) and \(v\in U_1\), there is a coherent sequence of marked tournaments \(T_K\), each obtained from the preceding one by an ordinal sum on the right, such that
\[
H(T_K)\equiv\alpha\bmod 2^K,\qquad C(u(T_K))\equiv v\bmod 2^K A.
\]
The mark restricts on the original blocks and is added when paths concatenate. One can start with one vertex and use at most \(1+(e+1)(K-1)(K+4)/2\) vertices at level \(K\). On each digit, the subset of the \(e+1\) specified block types needed is unique.

## 1. A marked end reversal is an exact generator

On \(i+2\) vertices, \(i\ge1\), orient all edges forward except last-to-first. The only path avoiding that edge is the sorted one. A path using it chooses precisely which of the \(i\) interior vertices go before the last vertex, and uses the others after the first. In both pieces the order must be increasing. Thus there are \(2^i\) such paths. Mark those by \(j\), all others by zero. The resulting pair of outputs is
\[
(1+2^i,\;1+2^i\zeta^j).
\]
An ordinal sum joins each earlier vertex to each later vertex. Paths visit blocks in order and are independently chosen in them, so both outputs multiply. The mark is defined by the same local arc rule at every level; no relabeling of earlier blocks is involved.

## 2. Frobenius against squaring is a full coordinate, not a squaring restriction

The map \(C\) is a filtration-preserving automorphism of \(U_1\). On \(U_i/U_{i+1}\) the square is trivial, and \(C\) induces the additive bijection \(x\mapsto-\bar\phi(x)\); completeness and successive corrections give an inverse preserving every \(U_i\). Alternatively the product
\[
\prod_{j=0}^{e-1}\phi^j(C(u))^{2^{e-1-j}}=u^{2^e-1}
\]
telescopes, and the odd root in \(U_1\) is unique. The entire unit-group kernel consists of Teichmüller units, not further principal units.

In contrast, \(U_1^2\) lies in \(U_2\), and its first digit in \(U_2/U_3\) must have trace zero: \((1+2a)^2=1+4(a+a^2)\). The image of \(a\mapsto a+a^2\) is the full trace-zero hyperplane. There is no further restriction since squaring maps \(U_2\) onto \(U_3\): each step on the filtration \(U_i\to U_{i+1}\), \(i\ge2\), induces the identity on the shifted associated graded, and lifts are completed successively. Therefore the scalar exponent-two rule, taken alone, misses a whole graded direction even after moving to the correct scale.

## 3. Fill both digits independently

For \(j=0,\ldots,e\), the first digit contributed by the \(j\)-th block at level \(i\) is \((1,\bar\zeta^j)\) in \(\mathbf F_2\oplus\mathbf F_{2^e}\) before applying \(C\). A relation on these columns gives a polynomial of degree at most \(e\) vanishing both at \(1\) and \(\bar\zeta\). It must vanish identically, since \(\bar\zeta\)'s degree-\(e\) irreducible polynomial does not vanish at \(1\). Thus these columns are a basis. To hit \((\alpha,v)\), first replace \(v\) by \(C^{-1}(v)\); at each level divide the desired pair by the already constructed product, and select the unique subset of columns determining the resulting leading digit. Successive steps preserve all earlier digits. The vertex count is at most \(1+(e+1)\sum_{i=1}^{K-1}(i+2)\).

Take \(\alpha=1\) and \(v\ne1\) with \(v_2(v-1)=m\). The ordinary counts are \(1\bmod 2^K\); their scalar specialization has trivial Frobenius-to-square defect modulo \(2^K\). But for \(K>m\), the marked endomorphism \(C(u)-1\) of the fixed free \(\mathbf Z_2\)-module \(A\) has exactly \(e\) Smith entries of valuation \(m\). This integral multiplicity survives at every later level, in one frame. It is deliberately not height-free: once any nontrivial block has appeared, the positive integer count with residue \(1\bmod 2^K\) is at least \(1+2^K\). Hence this compiler supplies no sublinear log-height bound and no positive-integer exact representation theorem.

## Transfers used

- [Golay 89 centroid chart](../05-knowledge/results/kaczynski_golay89_exact_centroid_carry_law_and_heptad_bridge_20261212.md): keep the multiplicative carry in a marked coordinate that transforms under Frobenius, even though rebracketing loses no quotient information.
- [Integral 9/4 tensor-sector separation](../05-knowledge/results/integral_tensor_leg_separation_marked_smith_seam.md): preserve the integral comparison coordinate, rather than recovering it from two scalar specializations.
- [Backward-arc path compiler](../05-knowledge/results/constructive_path_compiler_backward_arc_budget_20261127/README.md): use ordered free vertices as independent slots around a distinguished arc, then multiply only by a compatible ordinal gluing.
- [Exact height of the Rule 90 marked triangle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/rule90-marked-triangle-exact-local-height.md): the residue transfer \(x\mapsto-\bar\phi(x)\) is the all-precision version of retaining a lift on which squaring and formal dilation disagree. It neither asserts a global geometric Frobenius nor supplies the archimedean norm required for the absolute-shtuka program.
