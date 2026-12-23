# Sharp square-root escape law for split real polynomials

Source: [note 209 README](https://github.com/anthropics/crypto-notes/tree/main/notes/000209-or-probabilistic-degree-real), in particular its zero-escape model. Independently prove a sharp asymptotic for products of real affine linear forms on a binary cube; this does not extend to every real polynomial.

For a uniform binary input X, independently free each coordinate with probability η∈(0,1), and call an escape an input with P(X)=0 for which some assignment to the free coordinates gives nonzero P. For one nonconstant affine linear form L with m nonzero coefficients, escape occurs iff L(X)=0 and at least one of those m coordinates is free. In particular, by the Sperner antichain bound,

Pr(escape)≤ c_m[1−(1−η)^m], c_m=2^(−m) C(m,floor(m/2)).

Proof: complement variables with negative coefficients, making the nonzero coefficients positive. The zero level becomes an antichain in the subset lattice, hence has cardinality at most the central binomial coefficient. Equality is attained by L=sum X_i−floor(m/2). Odd m=2k−1 has c_m=c_(m+1) but smaller free probability. Therefore the exact dimension-free single-factor maximum is

M(η)=max_(k≥1) C(2k,k)4^(−k)[1−(1−η)^(2k)].

As η→0, M(η)~C sqrt(η), where
C=sqrt(2/π)(1−exp(−c))/sqrt(c)=0.509188133555939...
and c=1.256431208626169... is the unique positive root exp(c)=1+2c.

Indeed by Stirling the scaled expression at mη→c>0 converges to sqrt(2/π)(1−exp(−c))/sqrt(c). Values with mη→0 or ∞ tend to zero after division by sqrt(η), using c_m=O(m^−1/2) and 1−(1−η)^m≤min(mη,1). Thus every maximizing sequence stays in a compact positive range. Derivative gives the unique root above, proving the limit and mη→c. Direct recurrence gives maximizing m=12,126,1256 for η=.1,.01,.001 respectively.

For a product P of at most d affine linear factors, every escape implies an escape of some individual factor that vanishes initially (constant zero makes escape impossible, constant nonzero can be removed). The union bound gives Pr(escape)≤d M(η). This is asymptotically SHARP for fixed d, and even for d=o(η^−1/2) positive integer: choose even m~c/η and take P=∏_(j=0..d−1)(sum X_i−(m/2+2j)). Distinct roots are separated by two. On any root weight, freeing any single coordinate allows a flip to a nonroot weight; the other free coordinates may be left unchanged. By the central binomial ratio, these d root probabilities are uniformly (1+o(1))c_m whenever d=o(sqrt(m)). Thus the total escape probability is (1+o(1))d C sqrt(η).

The extremizer is a comb of separated central levels, not a single contiguous plateau. For an arbitrary root-weight set R⊂{0,...,m}, each k∈R belongs to a maximal run [l,h] contained in R. Conditioned on wt X=k, free one positions B~Bin(k,η), free zero positions A~Bin(m−k,η) independently. The exact conditional escape is 1−Pr(B≤k−l)Pr(A≤h−k); reachable weights form the full interval [k−B,k+A]. This gives a finite dynamic program for choosing d root weights (weighted interval selection with a one-site gap), whereas root count alone does not encode escape.

Connections:
- [Independent sign-bank geometry](https://github.com/eliottcassidy2000/math/commit/19ebde67e431a5b03c5cdcdd19af48f6b21ac36e): affine zero-level antichains only after named coefficient signs are resolved.
- [Bounded likelihood curvature](https://github.com/eliottcassidy2000/math/commit/18b7129e1d092a86d4018006b1d2f7b2b89b79f8): an exact extremizing scalar distribution yields a dimension-free asymptotic constant.
- [Cubic star-leaf concentration](https://github.com/eliottcassidy2000/math/commit/e8acc5a3f11477f37931d995c7a36485f7beb638): concentration vs spacing has opposite extremum in the zero-escape problem.
- [Fermat's first-hit sign-state walk](https://github.com/anthropics/crypto-notes/tree/main/notes/000087-pke-from-ro-needs-quantum-key) offers a structural analogy only: a named crossing event is not a terminal overlap count. Our result concerns ordinary real polynomials, and makes no claim about that protocol.
