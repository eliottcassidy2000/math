# One hidden layer suffices for entropy-optimal XOR correction

This fills the final observer case in Euler's conditional Hoeffding projection. For fixed B≥3 (odd or even), allow any size-vector law whose sizes differ from h/2 by O(sqrt(h)), uniformly, and whose total size parity is fixed. Under the independent baseline conditional on sizes, let ν be the XOR law and U its parity-class uniform law. There is a new joint law that preserves the entire size-vector law and the exact conditional product law of every B−1 layer subset, while making XOR exactly U. Its KL divergence from the baseline is (1+o(1))D(U||ν), asymptotically best possible. If ν=U, keep the original law.

## The extra step: use the hidden layer twice

Write E_S for conditional expectation given the size vector and the full layers in S, and A for conditional expectation given W, the full XOR. All norms are under the baseline unless specified. We need A E_S A small on centered W-functions, not E_S A small.

Fix the size vector temporarily and denote by P_J the baseline XOR law of the layers indexed by J. Uniform is always on the relevant parity coset. Uniformly in the permitted sizes, two or more independent near-half layers have L²(U) likelihood distance O(h^(-1/2)) from uniform, and B≥3 layers have sup likelihood distance o(1), in fact O(h^(1-B/2)). See the Fourier argument below.

If the hidden set has two or more layers, E_S A already averages using that near-uniform law, giving o(1) sup contraction on centered W-functions (centering relative to ν instead of uniform costs o(1)). The substantive case is one hidden layer. Let X have its uniform slice law Q; let V be XOR of the revealed B−1 layers. For each fixed W=w, the conditional law of X relative to Q has density proportional to the likelihood of V at w⊕X. The slice law Q has likelihood at most O(sqrt(h)) relative to parity-uniform; its L² norm is O(h^(1/4)). Hence uniformly in w,
\[
\mathbb E_Q |L_V(w\oplus X)-1|
\ \le\ O(h^{1/4})\,O(h^{-1/2})=O(h^{-1/4}).
\]
The normalization is 1+O(h^(-1/4)), proving that the conditional law of X is O(h^(-1/4)) in TV from its unconditional Q. This estimate is uniform over size vectors.

To evaluate A E_S A on a function f(w), first average under a new independent hidden row X'~Q with all other rows held fixed; then average conditional on W=w. This reads f(w⊕X⊕X'). Replacing the conditional X by its unconditional Q incurs at most O(h^(-1/4))||f||∞. Now X⊕X' is the XOR of two independent rows and is already near-uniform. Thus A E_S A is small even when E_S A itself smooths with just one thin slice. Finally average over the sizes conditional on W; the bounds were uniform.

## Solve the exact constrained correction

Let Q_low be the orthogonal projection onto the terms of conditional Hoeffding degree at most B−1 given all sizes. It is a fixed finite linear combination of the E_S over proper S, since B is fixed. It fixes constants. Put K=A Q_low A on functions of W. The preceding bounds give o(1) sup norm on mean-zero functions under ν. The same is true in L²: K minus the projection onto constants is self-adjoint and its spectral radius is bounded by the sup norm (one can center a general input at cost at most two).

Let f_0=U/ν−1 and v=(I−K)^(-1)f_0 using the convergent Neumann series on the centered space. Set g=(I−Q_low)v. Then Ag=f_0 exactly, and E_S g=0 for every proper S, including the size-vector-only condition. The positive density 1+g realizes the desired law, since ||f_0||∞=o(1), v has the same bound, and Q_low is bounded in sup norm. For the entropy, ||v−f_0||₂=o(||f_0||₂) and
\[
\|Q_{\rm low}v\|_2^2=\langle v,Kv\rangle=o(\|v\|_2^2).
\]
Therefore ||g−f_0||₂=o(||f_0||₂). The two uniformly small densities give D(new||baseline)=(1+o(1))D(U||ν) by the expansion of (1+t)log(1+t). Data processing gives D(U||ν) as a lower bound for every competing repair.

## Fourier bounds used above

On the h-cube a uniform n-subset has eigenvalue at weight j equal to the coefficient of z^j in (1−z)^n(1+z)^(h−n), divided by binom(h,j). In a fixed parity coset it suffices to use weights j≤h/2 because complementary characters differ by a constant sign there. For |2n−h|≤C sqrt(h), Cauchy at radius sqrt(j/(h−j)) after extracting (1−z²)^min(n,h−n) gives two bounds: (C' sqrt(j/h))^j for 1≤j≤δh, and exp(−hH(j/h)/2+O_C(sqrt(h)+log h)) on δh≤j≤h/2, where H(t)=−t log t−(1−t)log(1−t). For the first bound use binom(h,j)≥(h/j)^j and bound the leftover factor (1+radius)^|2n−h| by exp(O_C(sqrt(j))). For the second use the entropy estimate for binom(h,j) and the identity (1+radius²)^(h/2)/radius^j=exp(hH(j/h)/2).

For each fixed p≥3, summing binom(h,j) times the p-th powers of these bounds gives O(h^(1−p/2)). For small j the summand is bounded by (C''(j/h)^(p/2−1))^j: sum j=1,2,3 directly, then use j≤sqrt(h) and j>sqrt(h) separately, taking δ small. The entropy region is exponentially small. Apply p=4 and Parseval for two-row L²; apply p=B and Fourier inversion for B-row sup; powers for more than two in L² can only decrease. Thus all estimates are uniform over the allowed size menu, even when the menu grows with h.

The earlier finite all-h construction for even B remains different: it works without an asymptotic threshold and has an explicit multiplicative density. The projection here handles odd B, allows the size vector to vary, and attains the optimal leading entropy even with every proper conditional marginal preserved.
