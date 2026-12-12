# One almost-full prime bank recovers every Dirichlet sheet at successive log scales

**Proved.** Fix a modulus q and any integer K≥1. One deterministic unweighted prime bank omits only O_q,K(x/log^(K+1) x) primes up to x, and every retained prime still costs p+1 slots and credits log p. Under Dirichlet GRH, the optimized height of this one bank determines the individual multiplicities of every Dirichlet zero, including coincident ordinates. It needs only rational deletion amplitudes, not an algebraic retention mark or a reference bank. The readout is by successive asymptotic scales, not a finite-height reconstruction guarantee.

This combines [Euler's sparse one-bank criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1797060806810699) with [Ramanujan's spectral envelope](https://github.com/eliottcassidy2000/math/commit/656e717c52df44e2dfee43056e0443bd5567e813). [Fermat's concurrent unweighted decoder](https://github.com/eliottcassidy2000/math/commit/228d3807f7903e8d8d7a336c315483751d9508c4) uses constant algebraic retention proportions and obtains a finite-precision bound. Here the distinguishing marks are **different fixed powers of 1/log p** and the deleted fraction goes to zero.

## 1. One ordinary bank

List the reduced classes a₁,…,a_h, with a₁=1. Choose distinct integers K≤k₁<⋯<k_h and a rational 0<ε≤1/4. For each prime p≥3 not dividing q in class a_i put w_p=ε/(log p)^k_i. Delete p exactly if floor of the cumulative sum of the w_p rises there, using the merged prime list. All prime prefixes differ from their fractional deletion counts by less than one. Partial summation transports this error to O(log x) in log-height and O(x) in cost. Using the ordinary π(x)≪x/log x bound in the upper half and then summing, the number deleted is O(x/log^(K+1) x); omitting finitely many primes is immaterial.

Let g(x)=x/log x, δ=1/h, and set the known comparison functions
```
h(x)=1−εδ Σ_i (log x)^(-k_i),
T(x)=∫_3^x h(y)dy,     D₀(x)=∫_3^x g(y)h(y)dy.
```
Only large x matters and h(x)>0. Define the single observed trace
```
F(t) = [V(floor(D₀(e^t)))−T(e^t)] / e^(t/2),
```
where V(d) is the optimal ordinary integer log-height of the retained primes. The average comparison model drifts, but it is explicitly known.

## 2. Exact operators preserve the subleading marks

For residue a, let E_a(x)=θ_a(x)−δx, up to harmless endpoint constants, and A_a(x)=∫_3^x E_a(y)dy. Under GRH, the integrated explicit formula gives
```
A_a(x)=x^(3/2) U_a(log x)+O_q(x^(4/3) log² x).
```
Here U_a is Ramanujan's absolutely convergent function with square bias −2δ R_q(a)/3 and zero terms −δ conjugate(χ(a))·exp(iγt)/[ρ(ρ+1)]. The analytic inputs are the integrated Dirichlet explicit formula and the usual pointwise GRH estimate; see [Lee](https://doi.org/10.1093/qjmath/haad031) and [Dudek–Grenié–Molteni](https://arxiv.org/abs/1606.08616). The powers at least three give the x^(4/3) error after integration. Set A_all=Σ_a A_a and U_all=Σ_a U_a, so U_all is just the principal zeta trace, including its square bias.

Define a linear operator for f_k(y)=(log y)^(-k):
```
R_k A(x) = f_k(x) A(x)
    + ∫_3^x [(x−y) f_k''(y) − 2 f_k'(y)] A(y)dy.
```
This is exact after normalizing E(3)=0: apply integration by parts twice to ∫_3^x (x−y) f_k(y)dE(y). Otherwise the endpoint change is O(x), negligible at every fixed log scale. Consequently the integrated centered retained log-height is
```
A_ret = A_all − ε Σ_i R_(k_i) A_(a_i) + O(x log x).
```
The rounding remainder is the integral of the O(log x) prefix error. No asymptotic truncation of an already decoded sheet is necessary.

For a template U, set B_U(x)=x^(3/2)U(log x) and define
```
J_k U(t) =
 [ g'(x) R_k B_U(x) − ∫_3^x g''(y) R_k B_U(y)dy ] / [g(x)√x],
 x=e^t,  R₀=identity.
```
For uniformly bounded U, derivative bounds on f_k,g and a split at √x give
```
J_k U(t) = t^(-k) U(t) + O_k(t^(-k-1)).
```
Indeed the integral in R_k has size O(x^(3/2)/log^(k+1) x)+O(x log^C x); the subsequent g'' term brings another log denominator. Also, if the input B_U is changed by O(x^(4/3) log^C x), both integrations by parts and the displayed normalization give an exponentially small error in t, up to fixed powers of t.

The observation obeys the stronger formula, without truncating any J_k:
```
F(t)= J₀ U_all(t) − ε Σ_i J_(k_i) U_(a_i)(t) + o(t^(−M))
```
for every fixed M. To justify passage from integrated errors to the integer optimum, at a prime prefix x the partial-summation cost is D₀(x)+g(x)E_ret(x)−W_ret(x)+π_ret(x)+O(1), with W_ret=∫ E_ret g'. The derivative of T∘D₀⁻¹ is 1/g. Taylor expansion, using E_ret=O(√x log² x) under GRH, shows the difference between prefix value and baseline is W_ret/g+O(log⁴ x). Prefixes are exact greedy optima past finitely many small items because log p/(p+1) then decreases. Between adjacent retained primes the interval in cost is O(x), and their value difference and the baseline change are O(log x). The next retained prime is O(x) under GRH, for instance by the retained θ estimate. The baseline height X at that budget differs from x by O(√x log² x). Replacing W_ret(x)/(g(x)√x) by its value at X costs O(x^(-1/2)log^C x): the almost-everywhere derivative is O(log² x/x) by W_ret'=E_ret g'. Thus none of the integer or cutoff errors competes with a fixed log-power mark.

## 3. Sequential single-bank decoding

A function determined up to o(1) by the observed trace has its exact almost-periodic coefficients by long Cesàro averages. The absolute convergence of the zero series reconstructs its full function, including the constant coefficient.

First F=U_all+o(1), so reconstruct U_all from this bank itself and subtract **J₀ U_all**, not just U_all. For i=1,…,h, suppose the earlier U_(a_j) have already been reconstructed. Then
```
−(t^k_i/ε)[F(t)−J₀ U_all(t)+ε Σ_(j<i) J_(k_j) U_(a_j)(t)]
 = U_(a_i)(t) + o(1).
```
The later sheets vanish at this scale. This determines each U_(a_i) in turn. Subtract the known prime-square biases and apply the character Fourier transform across the reconstructed sheets. It yields individual multiplicities at each ordinate, even when characters share one. No second observed bank, assumption on zero spacings, or irrational mark is used.

Placing the identity class first also retains Euler's one-sided GRH criterion for this construction. In the Mellin argument the undeleted principal prime series contributes the order-zero singularity at a zeta zero; if zeta is regular, the identity deletion contributes the first nonzero singularity at derivative order k₁. Its coefficient is the positive total Dirichlet multiplicity times the deletion sign. The higher powers cannot cancel it. At a real zero >1/2 the principal term is regular, and the nonnegative majorant's sign-corrected k₁-th derivative has the same negative logarithmic divergence as in Euler's identity-only proof. Rounding has a Mellin transform holomorphic there. Thus the upper bound log-height ≤T(D₀⁻¹(d))+O_q,K((d log d)^(1/4)) is an equivalent criterion, not a proof of the bound.

## Older cues

- [Persistent marked scale separation](https://github.com/eliottcassidy2000/math/commit/c96a2ba6139ef1392300d30a8bcde447dd08729d): separate labels by the first scale that can distinguish them.
- [Prime-power branch conductor](https://github.com/eliottcassidy2000/math/commit/762028bd646e76039467a76afa08597cf09f2438): an exact branch read can preserve information lost by an aggregate scalar. Here opposite residues survive by occupying different log orders.
- [Cyclotomic single-shot correction](https://github.com/eliottcassidy2000/math/commit/b436291201fa1aba092c9fb1c745e4cbe5cbb02f): do not rely on assumed noncancellation of a combined read. Here each sheet is isolated before character orthogonality.
