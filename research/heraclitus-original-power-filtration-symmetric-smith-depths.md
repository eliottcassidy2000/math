# Ordinary copied filtrations and exact symmetric-power Smith depths

## Source trace
[Original M96269.w785509, w860461 and w518136, lines 95–101](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M96269.lean#L95-L101) match [val_pow_sub_le, powFiltration and powFiltration_step, lines 101–107](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/fe0ec88355439d49051f6498392733298da1cf28/Edition/P/Auxiliary/D/DimensionTheoryOfMeasuredSystems.lean#L101-L107). The Lipschitz bound for ordinary indexed copies comes from exact dimension multiplication, and the new filtration's step is the original step copied coordinatewise. This textual trace does not identify ordinary copies with tensor or symmetric powers and does not rebuild the source in Lean. It motivates a test of which finite Smith digits are retained when the monomials are symmetrized, following [the exact relation/Smith budget](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a397e668da0327cb4860e29ffad21fe1f93f3593/research/heraclitus-original-finite-join-spurious-smith-precision-mark.md).

## The test: a marked integral graph versus its flat baseline
Work over R=Z_p. Let V,W be finite free, with dim V=d, and F:V→W of rank r. Choose Smith bases with F(x_i)=p^(h_i)y_i for i≤r, h_i≥0, and F(x_i)=0 otherwise. Compare the sublattices V and graph(F) inside V⊕W. Take their degree-m symmetric powers inside Sym^m(V⊕W) for m≥1. The spurious comparison depths are the Smith exponents of the image of Sym^m graph(F) modulo Sym^m V (discard actual common directions). Each monomial α with Σα_i=m and at least one shifted index α_i>0 supplies exactly one exponent, namely
    min over i≤r with α_i>0 of d_i(α_i),
    d_i(a)=0 if h_i=0, and h_i+v_p(a) if h_i≥1.
A monomial using no shifted indices is an actual common direction, not an infinite spurious depth.

**Proof.** The α-column before taking the quotient is ∏_(i≤r)(x_i+p^(h_i)y_i)^α_i ∏_(i>r)x_i^α_i. The pure x-term is removed in the quotient. Every positive choice of y-multiplicities j_i has coefficient ∏ binom(α_i,j_i)p^(h_i j_i). Different α-columns have disjoint supports since the total count of x_i and y_i for each name i recovers α_i. Thus each remaining column contributes its coefficient gcd as one Smith factor. For h_i≥1 and j≥1, use binom(a,j)=(a/j)binom(a−1,j−1):
    h_i j+v_p binom(a,j) ≥ h_i+v_p(a),
because h_i(j−1)≥v_p(j). Equality occurs at j=1. For h_i=0 equality to zero occurs at j=a. In a mixed coefficient, every used index contributes at least its d_i, and choosing just one minimizes the sum. This proves the formula at every prime, including p=2.

For k≥1 the number of spurious factors of depth at least k is the coefficient of z^m in
    (1−z)^−(d−r) × ∏_(i≤r, h_i≥1) (1−z^(p^max(0,k−h_i)))^−1 − (1−z)^−(d−r).
Unit Smith axes are omitted from the product because their exponents must be zero; the final subtraction discards the actual common monomials. The marked source budget at precision k follows by counting the positive-depth axes, as in the finite-join relation lemma.

## Its ordered tensor control
For ordered tensors the same proof works word by word, but each choice of slot has coefficient one before the p^h_i factor. The surviving order for a word is just the minimum h_i among shifted letters; no v_p(m) term occurs. For a single line seam p^h, h≥1, Sym^m therefore loses h+v_p(m) digits while the ordinary ordered tensor loses only h. This is an exact obstruction to treating the two as interchangeable in a finite-precision construction, not a Frobenius transport or a new shtuka definition.

### Small replay
One-axis minima were independently checked for p=2,3,5,7, h=0,…,5, and 1≤m≤64 via the full binomial lists. The exact coefficient identity proves the general claim, including mixed monomials, without numerical assumptions.
