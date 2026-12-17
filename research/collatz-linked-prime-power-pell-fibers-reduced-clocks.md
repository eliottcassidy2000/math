# Linked Pell square fibers at prime powers: reduced clocks and one common free kernel

Combine the [prime-power square fiber calculation](https://github.com/eliottcassidy2000/math/blob/88c4913da79d0c3353c3d7059272901347870b44/research/hardy-collatz-pell-square-shadow-all-prime-power-fibers.md) with the [field-level linked component law](https://github.com/eliottcassidy2000/math/blob/fa255ff9fc56c326288136c1a04c44bbdc340709/research/ramanujan-collatz-linked-reflection-fibers-exact-component-law.md). For already specified observations of an exponent e, every local prime-power fiber is **one or two complete residue classes modulo one reduced clock**. Glue those reduced clocks first; all unobserved high digits then form a single shared kernel, not independent per-report multiplicities.

## Reduced local clocks

Use the prime-power note's m,s,r,c₀ and lifted center c, physical clock L=m p^max(0,A−s), and p≥7. The following table gives smaller clock l and its available residues, relative to e:

- No mod-p reflection: l=L, only e.
- Reflection stops at digit r<s: at A≤r take l=L=m and residues e,c₀−e. At A>r, a nonfixed base phase has l=L and only e; a fixed base phase has l=m p^max(0,A−s−r) and only e.
- Reflection lifts and the base phase is nonfixed: l=L, residues e,c−e.
- Reflection lifts and the base phase is fixed: write e=e₀+mk and the center of reflection on k as k_*. Set b=max(0,A−2s), ν=v_p(k−k_*). When 2ν≥b, take l=m p^ceil(b/2), only e. Otherwise l=m p^(b−ν), residues e,c−e.

Repeated residues in this table are taken only once. To verify the last row, the prime-power identity reduces to (k′−k_*)²≡(k−k_*)² mod p^b. In the central case this means k′−k_* divisible by p^ceil(b/2). Otherwise each root is congruent to k or 2k_*−k mod p^(b−ν), because the two signed factors are separated by valuation ν at odd p. The rest of the table follows by the nonfixed and truncated valuation formulas. In every case the fiber is the full pullback of these classes to L.

## Link it once

Let M be any optional marked congruence modulus, satisfied by e. Define
```
L_tot = lcm(M,L₁,…,L_s),   l_tot=lcm(M,l₁,…,l_s).
```
On each reduced clock l_i take the observed residue e and its other residue if present. Apply the same pairwise component rule, using gcd(l_i,l_j) rather than gcd(L_i,L_j), and disable an individual alternative only if it conflicts with the marked congruence on gcd(l_i,M). If c_free is the number of non-disabled components, exactly 2^c_free residues survive modulo l_tot. Every one has L_tot/l_tot full lifts. Thus the exact number of linked exponents modulo the physical period is
```
2^c_free · L_tot/l_tot.
```

For example at p=7 the physical period at A=3 is 28 and a fixed base phase has reduced clock 4. Thus a single such read leaves seven exponents, but a marked modulus divisible by 7 cuts this to one; multiplying a local sevenfold ambiguity by a separate lane count would give the wrong answer. Repeating the same observation or refining other rows changes the *shared* lcm kernel, not a product of local multiplicities. This is exact fiber accounting, not a wider Collatz exclusion.