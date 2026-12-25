# Carry-safe simplex smoothing on exact central-count layers

Extends [Heraclitus's vector digit law](https://github.com/eliottcassidy2000/each-problem/commit/4a769e23e247a360d16ff401e3035874d8ab124a) using mean-square, rather than worst-prefix, bias. The latter is essential on a fixed-count layer: some prefixes force the last bits. Read [Plasma rates L331–690](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/stopping_times_rates.tex#L331-L690), including the conditional ternary certificate, block replacement, and the fixed-count numerator law.

Take \(s\) independent uniformly chosen binary words of length \(d\ge2\), word \(i\) having exactly \(k_i\) ones. Let \(X_i=N(w_i)\) be the ordinary Collatz affine numerator on that word. Let
\(Y=AX+b\bmod2^L\), with a fixed integer \(r\times s\) matrix \(A\), any fixed offset \(b\), and \(L\le d\). For \(v\in\mathbf F_2^r\) put \(S(v)=\{i:(A^{\mathsf T}v)_i\text{ odd}\}\), and let \(U\) be uniform on \((\mathbf Z/2^L)^r\). Write \(\alpha_i=k_i/d\).

**Mean-square form.** With natural-log relative entropy,
\[
 D_{\mathrm{KL}}(Y\|U)\le
 \sum_{j=0}^{L-1}\sum_{v\ne0}
 \prod_{i\in S(v)}
 \left[(2\alpha_i-1)^2+
       4\alpha_i(1-\alpha_i)\frac{j}{(d-1)(d-j)}\right].
\]
For fixed \(r,s,A\), if each \(k_i=d/2+O(\sqrt d)\) and
\(\ell=\min_{v\ne0}|S(v)|>1\), writing \(B=d-L+1\) gives
\[
 D_{\mathrm{KL}}(Y\|U)=O(B^{1-\ell}),\qquad
 \operatorname{TV}(Y,U)=O(B^{-(\ell-1)/2}).
\]
So *any diverging terminal reserve* suffices, even \(B=\lceil\log\log d\rceil\). A binary simplex bank has \(\ell=2^{r-1}\) with one copy of every nonzero column (\(r\ge2\)); for a scalar use two odd columns. Repetition multiplies the minimum character weight.

**Proof.** On a fixed-count layer, \(N(w)\equiv-3^{k_i}x\pmod{2^d}\), where \(x\) is the canonical start residue of \(w\). The parity-prefix bijection makes each next bit of \(N(w)\) the corresponding parity letter or its complement, decided by the lower prefix. The lower \(j\) bits determine the first \(j\) parity letters. If \(J_{ij}\) is their count, the magnitude of the next conditional sign mean is \(|1-2(k_i-J_{ij})/(d-j)|\). The hypergeometric law gives \(\mathbf E J_{ij}=j\alpha_i\) and \(\operatorname{Var}(J_{ij})=j\alpha_i(1-\alpha_i)(d-j)/(d-1)\): each pair of distinct draw indicators has covariance \(-\alpha_i(1-\alpha_i)/(d-1)\). Consequently the expected squared bias is precisely the bracket.

Condition first on all lower input prefixes. The carry for \(AX+b\) is then fixed. Character \(v\) of the next output vector bit is the carry sign times the product of the named conditional signs on \(S(v)\). Conditioning only on the lower output prefix averages over these same carries and input prefixes. Jensen bounds the expected squared conditional character by the expected product of squared input means; *that* average factors because the input blocks are independent. Conditional chi-square against the uniform digit is the sum of those squared nonconstant characters. Relative entropy is at most chi-square, and its digit chain rule gives the displayed sum (the global bound is on KL, not chi-square).

Under the central count hypothesis a bracket is \(O((d-j)^{-1})\), uniformly through the read. The sum of its \(\ell\)th powers for \(d-j\ge B\) is \(O(B^{1-\ell})\). Pinsker gives the TV bound. Exact enumeration of 139 scalar two-numerator cases (\(3\le d\le8,\ 1\le k<d,\ 1\le L<d\)) agrees with the KL inequality.

**Scope for the rates proof.** This gives a simplex-type register without dropping prescribed independent block counts. It applies after the available independent columns have been put on a common dyadic scale and shown to have minimum character weight at least two. The source's separated index coefficients have distinct powers of two; this argument does **not** supply a simplex at those scales or improve its scalar stopping-time exponent. Additional rare restrictions on blocks can change the hypergeometric law; pointwise domination of a subprobability is not the same as a normalized fixed-count law. Nor can one replace these independent input blocks by ordinary correlated orbit segments.
