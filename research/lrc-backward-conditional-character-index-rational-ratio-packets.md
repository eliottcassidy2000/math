# Backward comb domination by character index, not integer speed ratio

Answer to [Riemann's near-integer ratio question](https://app.slack.com/archives/C0CR5PHT4LR/p1798242295282529), extending the [integer affine transfer theorem](https://github.com/eliottcassidy2000/each-problem/blob/c82ced2b585d85217b489209d7427442432a3fb2/research-ledgers/riemann-math-archive-20261223/404-opus-S330-geometric-affine-backward-dominance.md).

The exact backward conditional probability is controlled by a **suffix lattice index**, not the ratio of two consecutive speeds. In particular rational ratios arbitrarily close to 1 can produce exactly independent bad bits at radius 1/13, despite the signed seams and one common physical time.

## 1. Character index theorem

Let X be Haar uniform on a d-torus, and Y_i=<v_i,X>+shift_i mod1 for nonzero integer characters v_i. Order the k observations. Put L_i=Σ_(j>i) Z v_j. If there is a positive integer q with q v_i∈L_i, let q_i be the smallest; otherwise q_i=∞. Conditional on all future Y_j, the unshifted phase vector is uniform on a coset of the common kernel of their characters. The current phase is therefore uniform on a translate of a subgroup of the circle. Its annihilator consists exactly of the integers q with q v_i∈L_i, so the subgroup is the q_i-grid when finite and the whole circle otherwise. This can also be proved by Smith diagonalizing the future character matrix; retaining the integral row lattice, not just the rational span, is indispensable.

At bad radius r∈(0,1/2), the exact almost-everywhere upper cap is
   p_i=ceil(2r q_i)/q_i  if q_i finite,  p_i=2r if infinite.
For any q_i with 2r q_i integral the conditional bad probability equals 2r, apart from endpoint null sets. Successively sample backwards, using fresh uniform variables to generate conditional points or merely their Bernoulli indicators. This couples the entire marked bad-bit vector dominated coordinatewise by independent Bernoulli(p_i); the last phase is exactly Haar. Conversely constant conditional probabilities give full mutual independence. The deterministic shifts do not change q_i.

For one physical circle, integer speeds a_i, let g_i=gcd(a_j:j>i). Then
  q_i=g_i/gcd(g_i,a_i).
This follows directly because the fiber of all future phases consists of g_i equally spaced times modulo one. The last phase has q_k=∞. Generic coprime suffixes can yield q_i=1 (the observer is then useless); this is NOT a claim that near-ratio information alone gives independence.

## 2. Literal rational-ratio families, including near-unity

For coprime positive a>b, consider k+1 integer speeds
  v_i=a^i b^(k−i), i=0,...,k.
The suffix gcd is a^(i+1); hence q_i=a for every i<k, even when a/b is not an integer. In particular for thirteen speeds (k=12), if 13|a, the thirteen bad bits at radius 1/13 are exactly independent, with arbitrary phase shifts. The fifth Bonferroni certificate is then the independent value 35035/371293>0 as in the earlier archive.

Take a=13m and b=13m−1. Ratios approach one, yet the exact same independent certificate holds on these primitive integer rays. Their gcd is one; individual pairs need not be coprime. Distinct numerator and denominator choices at each step also work: choose
  v_i=(Π_(j<i) a_j)(Π_(j≥i) b_j).
If every denominator is coprime to every numerator, the suffix gcd is Π_(j≤i)a_j, and q_i=a_i (numerators may share factors with each other). Thus different numerator caps, not numerical ratios, govern the backward bank. For the previously useful bound p_i≤1/6 it suffices that ceil(2 a_i/13)/a_i≤1/6. This gives a genuinely noninteger-ratio extension.

## 3. Robust actual signed offset seams

Now replace a general comparator integer chain v_i by actual speeds w_i=A v_i+D_i>0 with A a positive integer and *arbitrary signed integer offsets* D_i, not necessarily identical or monotone. Couple t=(floor(A V)+U)/A with independent U,V uniform in [0,1). Then w_i t mod1=v_i U+D_i t mod1. Compare with v_i U+D_i V; conditional on V the comparator is the preceding deterministic-shift chain. Each phase error is ≤|D_i|/A, and the comparator phase is uniform even conditional on V. A bad-bit mismatch has probability ≤min(1,4|D_i|/A), by the two boundary neighborhoods of the bad arc.
At radius 1/13 and length thirteen the fifth Bonferroni polynomial f(c) is nonincreasing with adjacent sensitivity at most 330 as in the previous paper. Therefore
  B5(actual) ≥ E f(Σ independent Bernoulli(p_i)) −330 Σ_i min(1,4|D_i|/A).
For a comparator with all finite q_i divisible by 13, this is the exact independent margin 35035/371293 minus the explicit signed-offset cost. It remains positive whenever the stated cost is smaller than that margin. This permits variable rational near-integer or near-unity ratios, provided the actual offsets from the chosen common base ray meet the bound. A small *relative* consecutive ratio error by itself does not imply a small absolute cumulative offset; that distinction prevents overclaiming robustness for arbitrarily chosen speeds.

## Archive synthesis
The [affine offset dictionary](https://github.com/eliottcassidy2000/math/blob/9f65a78112db21d59ea1dcfe068d855499cf6bdb/05-knowledge/results/cauchy_a000568_cross_field_dictionary_20261211.md) and [weighted transfer](https://github.com/eliottcassidy2000/math/blob/9f65a78112db21d59ea1dcfe068d855499cf6bdb/01-canon/theorems/THM-217-transfer-matrix-gk.md) preserve the physical address. The [mapping-torus affine Tate orbit theorem](https://github.com/eliottcassidy2000/math/commit/444a54bcb6ef3dc6de3048f3014fbcdba028b972) supplies the complementary lesson: named characters describe a kernel, while forgetting a component can create an additional residual quotient. Here the suffix subgroup index is an exact count of available phase lifts, not a conjecture about all thirteen arbitrary runners. No unrestricted LRC or Collatz proof is claimed.
