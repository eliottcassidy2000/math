# Signed Gilbreath phase bank of MRB converges unconditionally at every depth

The previous [tournament/Gilbreath Walsh bank](./shannon-a000568-gilbreath-mrb-coherent-walsh-bank.md) translates each unsigned parity character into a genuine MRB Galois phase and isolates a conjectural prime-correlation condition. Here is the stronger **signed** construction which needs no conjectural correlations at all.

Let p_i run over odd primes and b_i be the second normalized binary digit of A000568(p_i), i.e. b_i=1 iff p_i≡1 mod4. At any depth r≥0 let c_i=(Δ^r b)_i over F₂, read as 0 or1. The next gate parity is c_i XOR c_(i+1). Instead of converting that gate to an unsigned sign or 0/1 mark, retain its signed integer orientation
ε_i=c_(i+1)−c_i ∈{−1,0,1}.
Then |ε_i|=c_i XOR c_(i+1). The nonzero signed gates alternate, so every finite run has partial sum bounded by 1. The unsigned gate determines the signed one from just **one initial bit c_1**, because successive XORs reconstruct every c_i. The two possible choices are exact global converses.

Use the coherent Galois tuple a=1, b_(p_i)=2ε_i on the odd prime lanes, and b_2=0. These even translations satisfy the quadratic seam at every finite truncation. The marked MRB phase is θ_(p_i)=4π ε_i. The [actual bounded-prime phase theorem](./mrb-coherent-galois-phase-vertical-support.md) says convergence of the transformed MRB partial sums reduces to convergence of Σ ε_i/(p_i−1).

**Uniform convergence without prime distribution.** For w_i=1/(p_i−1), summation by parts gives exactly
Σ_(i≥j) ε_i w_i = −c_j w_j + Σ_(i>j) c_i (w_(i−1)−w_i).
The right-hand sum is absolutely convergent and lies between 0 and w_j; consequently the linear phase tail has magnitude at most w_j, independently of r or the gate word. The sign is determined by the initial bit c_j=0 or1, unless the tail is constant. No knowledge of consecutive-prime correlations is used. The nonlinear residual is uniformly absolutely convergent by the bounded phase estimate, and its tail after truncating the prime marks above P is O(log P/P), also uniform in r.

Hence at **every** Gilbreath depth the signed-gate phase induces a coherent MRB transformed-sequence limit; the full depth family has a uniform tail bound. In fact the map from any binary one-sided c-word to the resulting complex limit is continuous in the product topology, since these two tail estimates are uniform. Its image is compact, unlike the noncompact vertical support of freely chosen independent prime signs.

There are two exact senses in which this keeps the missing information: the absolute gate forgets its source/target orientation, but the one initial bit restores it, and treating the restored orientation as a telescoping difference rather than an unsigned character eliminates the potentially divergent prime-correlation layer. This is the intended half-address/integer-gluing analogy: the same XOR stencil can yield either a conditionally unbounded phase bank or a compact uniformly convergent one when we preserve the directed comparison.

It does not prove Gilbreath's leading wall or continuity of Galois automorphisms at the MRB limit. It supplies an unconditional, actual common-frame arithmetic construction from every tournament-derived gate row, while the unsigned Walsh convergence question remains distinct.
