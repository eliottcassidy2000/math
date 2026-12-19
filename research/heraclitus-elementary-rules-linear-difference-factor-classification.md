# Which of the 256 elementary rules admit a spatial difference quotient?

The starting distinction is exact. Modulo 2, an absolute difference |a−b| equals a+b. For a half-gap transcript the adjacent-XOR row advances by 1+S, where S is the spatial shift. Centering a second such step gives S⁻¹(1+S)²=S⁻¹+S, i.e. Rule 90. This applies to the **parity** transcript, not to the integer Gilbreath wall. The [Rule 30 prizes](https://www.rule30prize.org/) concern the fixed single-seed center column. The classification here concerns full configurations and does not settle any of those three questions.

## Complete factor criterion

Let F be an elementary binary CA with local rule f(a,b,c), and let P(S) be any nonzero finite linear spatial filter over F₂. Multiplying by a monomial merely shifts the output, so take P to have constant and leading coefficient 1 and degree d. Asking for a factor means asking for a deterministic map G with P∘F=G∘P on all bi-infinite tapes; no locality assumption on G is needed for necessity.

- For d=0 there is no loss of information.
- For d=1, P=1+S after the harmless shift. Exactly **32** elementary rule numbers admit the factor: those for which f(a+1,b+1,c+1)+f(a,b,c) is one constant δ, independent of a,b,c. Exactly 16 of them are nonlinear. Each of the 16 resulting edge rules arises from two complementary original rules.
- For every d≥2, **exactly the 16 affine rules** admit the factor. This covers every higher spatial difference (1+S)^j for j≥2, and also filters that are not pure differences.

The map P is onto by the bilateral linear recurrence, and its kernel has arbitrary initial symbols on any consecutive d sites. Factoring is equivalent to invariance of P∘F under all kernel additions. For d=1 the kernel consists of the constant tapes. Hence f(x+1)+f(x) must have a spatially constant value on every tape. Any two triples can be embedded at disjoint sites of the same tape, so the local value must be a universal constant. Conversely that condition is sufficient. Write
```
f(a,b,c) = δ b + g(a+b,b+c).
```
For edge symbols u,v,w the exact induced rule is δv+g(u,v)+g(v,w). The constant term of g cancels; if g(U,V)=c+A U+B V+E UV, the edge rule is A u+(δ+A+B)v+B w+E v(u+w). It is nonlinear exactly if E=1, in which case simultaneous complement changes it by u+w, which is not a constant. Thus even among the 16 nonlinear rules that pass once, **none passes a second adjacent-difference quotient**.

For d≥2, take the output of P∘F at one site and vary its leftmost input. Only the first summand in the filter sees that input. Invariance under adding a kernel vector forces the left Boolean derivative of f to be invariant under arbitrary changes in the other two symbols: the kernel supplies any two consecutive symbols. Thus that derivative is constant, so peel that affine input term. The same argument applies to the remaining two-site rule, and the last one-site term is affine automatically. Conversely any affine rule descends through P by linearity, with its constant replaced by that constant times P(1). The proof generalizes: for a local binary rule of width L, any filter of degree at least L−1 forces an affine rule.

Rule 30 is absent from the first difference list: its complement discrepancy is not a constant. This is a nontransfer certificate, not a prediction method for its center trace.

## All sixteen affine controls have a trivial center regime

Write an affine rule as A S⁻¹+B+C S plus a constant δ. For a single initial defect, separate the uniform background, which follows b_(t+1)=δ+(A+B+C)b_t with b_0=0. The defect's central bit at t≥1 is exactly B. Indeed in characteristic two the t-th power of the Laurent polynomial factors over the binary digits of t. A nonzero exponent chosen at the largest used digit cannot cancel with smaller powers of two (whose sum is smaller), so the constant coefficient comes only by choosing the central term in every factor. Thus six affine rules are eventually all zero at the center, six eventually all one, and the remaining four alternate. This confirms that Rule 90 is an exact parity model for Gilbreath but an uninformative direct control for central aperiodicity. It does not rule out other mechanisms relating the two problems.

## Exact 256-rule replay

Number the neighborhoods by 4a+2b+c and use bit u of the Wolfram rule for neighborhood u. Exact enumeration gives:
- Affine rules: 0, 15, 51, 60, 85, 90, 102, 105, 150, 153, 165, 170, 195, 204, 240, 255.
- Rules admitting the first difference: 0, 15, 23, 24, 36, 43, 51, 60, 66, 77, 85, 90, 102, 105, 113, 126, 129, 142, 150, 153, 165, 170, 178, 189, 195, 204, 212, 219, 231, 232, 240, 255.
- Induced rule : two source rules:
  - 0: 0, 255
  - 18: 126, 129
  - 46: 66, 189
  - 60: 60, 195
  - 72: 36, 219
  - 90: 90, 165
  - 102: 102, 153
  - 116: 24, 231
  - 132: 23, 232
  - 150: 105, 150
  - 170: 85, 170
  - 184: 43, 212
  - 204: 51, 204
  - 222: 77, 178
  - 226: 113, 142
  - 240: 15, 240

Replay: for each rule test whether f(u) XOR f(u XOR 7) is independent of u=0,…,7. For each passing rule and each length-three edge word, integrate to four bits starting at zero, apply the original rule to its two overlapping triples, and XOR their outputs. Testing affineness by matching the constant and three linear coefficients on all eight neighborhoods gives the affine list independently of the quotient test. These are exhaustive finite truth-table checks, not empirical evidence for any of the prizes.
