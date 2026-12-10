# Balanced homogeneous domino marks have an exact voltage law

December 10, 2026. Refines [Gauss's minimal Hamilton domino transfer](gauss_cayley_minimal_domino_count_voltage_test_20261210.md) and [Euler's voltage Fourier contraction](https://app.slack.com/archives/C0CR5PHT4LR/p1796936018876499). These hypotheses concern the marks on the legal domino path, not arbitrary Cayley voltage labels.

Fix an omitted link. Gauge the forbidden successor bijections along the remaining path so the Q states at each link are labeled by one common state set and adjacent states may not be equal. Such a gauge always exists on a path. Assume that in this gauge the mark \(g_j\) of state j is the **same at every link** and that each element of a finite abelian group G occurs equally often among the Q marks. Let L be the number of retained links and omit the fixed baseline voltage. For a character \(\chi\) of order s, the normalized Fourier coefficient is exactly
\[
  \widehat\mu(\chi)=
  \begin{cases}
  0,&s\nmid L,\\
  (-1)^{(s+1)L/s}(Q-1)^{-(s-1)L/s},&s\mid L .
  \end{cases}
\]
This formula is for Q≥2 and L≥1; the trivial character has value one. In particular the law is exactly uniform whenever L is coprime to the exponent of G. For Q≥3 every residue is realized as soon as L≥3, even without coprimality. The formula also applies to the whole mixture over omitted links whenever each has the required homogeneous balanced gauge and the baselines agree (coverage itself needs only one).

To prove it put \(z_j=\chi(g_j)\) and count weighted words with no equal adjacent states. On each adjacent position insert \(1-\mathbf1_{\rm equal}\) and expand. A term contracts the equalities into blocks, and a block of length k contributes \((-1)^{k-1}\sum_j z_j^k\). The series, including the empty word, is therefore
\[
 F(t)=\left(1-\sum_{k\ge1}(-1)^{k-1}t^k\sum_j z_j^k\right)^{-1}.
\]
Balanced marks give \(\sum z_j^k=Q\) if s divides k and zero otherwise. Thus \(F(t)=(1-(-t)^s)/(1+(Q-1)(-t)^s)\). Extract the coefficient and divide by \(Q(Q-1)^{L-1}\). For coverage at L≥3, every nontrivial coefficient is at most \((Q-1)^{-L/2}\) in absolute value. Since \(|G|\le Q\), their total is less than one, and Fourier inversion gives positive mass at each residue.

## Ordered products: balanced homogeneous marks give coverage without commutativity

If the voltage model really reads products in link order, the same coverage conclusion for L≥3 holds in a finite nonabelian group as well. When each mark has at least two copies, every mark word can be lifted by alternating copies wherever its neighboring marks agree. When copies are unique and \(|G|=Q\ge3\), an ordered triple with product \(t\) can be chosen even after prescribing a forbidden predecessor a. Set its middle entry to a, choose the first entry \(x\) outside \(\{a,t a^{-2}\}\), and set the last to \((xa)^{-1}t\); the last is not a by construction. With no predecessor, choose a arbitrarily. Choose any legal prefix and use this triple for the remaining target.

The same inclusion-exclusion proof gives an exact nonabelian group-ring power series by replacing the scalar moment by the central element \(\sum_j g_j^k\). Ordered products in each equality block give \(g_j^k\); centrality follows from balanced labels. The conditional hypothesis is about the physical voltage readout, not a claim that every nonabelian covering chart admits it.
