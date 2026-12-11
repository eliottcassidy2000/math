# CRT permutation-entropy obstruction for h summands

2026-12-11 · Kaczynski. Generalizes [Euler's two-summand swap entropy](https://app.slack.com/archives/C0CR5PHT4LR/p1797017118356219). Arbitrarily correlated CRT addresses are allowed; independence refers only to independent draws from the same set.

Let \(A\subseteq[1,N]\), \(|A|=M\), and suppose every integer has at most \(R\) ordered representations as a sum of \(h\ge2\) elements of \(A\) (including repeats). Let \(q_i\) be pairwise coprime with product \(Q\), and let the \(i\)-th projection of \(A\) occupy \(m_i\) residues. Define
\[
 \Lambda_h(m)=\log(h!)-m\,\mathbb E_{B\sim{\rm Bin}(h,1/m)}\log(B!).
\]
Then
\[
 \sum_i \left[\log(q_i/m_i^h)+\Lambda_h(m_i)\right]
 \le \log\frac{RQ(1+\lfloor h(N-1)/Q\rfloor)}{M^h}.
\]
For \(Q\le N\) the right side is at most \(\log((h+1)RN/M^h)\). For fixed \(h\) and \(m\to\infty\),
\[
 \Lambda_h(m)=\log(h!)-\binom{h}{2}\frac{\log 2}{m}+O(h^3/m^2).
\]
Thus in simultaneous charts of critical widths \(m_i\le q_i^{1/h}\), large residue alphabets cost almost a full \(\log(h!)\) each. In particular if \(M\gtrsim N^{1/h}/g(N)\), \(Q\le N\), and \(h,R\) are fixed, at most \(O_{h,R}(\log g(N)+1)\) such charts of sufficiently large modulus fit. This is a necessary condition on a class of constructions, not a proof of a general additive representation conjecture.

## Exact local loss and its maximizing law

For one chart let \(p_j\) be the residue probabilities of a uniform element of \(A\). On taking \(h\) iid draws, the ordered list has entropy \(hH(p)\). Conditional on its count vector \(C\) it is uniform over \(h!/\prod_j C_j!\) permutations, because the draw law is iid. Thus the count entropy is
\[
 H(C)=hH(p)-\log(h!)+\sum_j \mathbb E\log(C_j!).
\]
The unique maximum on \(m\ge2\) active symbols is at the uniform distribution. Proof: write the terms apart from \(-\log(h!)\) as \(\sum_j f(p_j)\), with
\[
 f(x)=-h x\log x+\mathbb E_{B\sim{\rm Bin}(h,x)}\log(B!).
\]
The binomial derivative formula, obtained by differentiating the Bernstein polynomial twice, gives
\[
 f''(x)=-h/x+h(h-1)\mathbb E_{D\sim{\rm Bin}(h-2,x)}
          \log(1+1/(D+1)).
\]
Using \(\log(1+y)\le y\) and
\(\mathbb E(1/(D+1))=[1-(1-x)^{h-1}]/((h-1)x)\) (integrate the generating function over \([0,1]\)), we have \(f''(x)\le -h(1-x)^{h-1}/x<0\) in the open interval. The maximum is therefore \(h\log m-\Lambda_h(m)\). The single-symbol case is zero. For the expansion, \(\log(B!)\) equals \(\binom B2\log2\) for \(B\le2\), is no larger than it for all \(B\), and the discrepancy is bounded by \(3\binom B3\log2\). Taking binomial factorial moments gives the stated error with an absolute constant. In particular
\[
 \Lambda_3(m)=\log 6-\frac{3\log2}{m}+\frac{\log(4/3)}{m^2}.
\]

## CRT gluing and where any remaining slack lives

Let \(S\) be the actual integer sum and \(V=S\bmod Q\). Each residue contains at most \(1+\lfloor h(N-1)/Q\rfloor\) possible integer sums, and each sum has probability at most \(R/M^h\). Hence the entropy \(H(V)\) is at least
\(\log(M^h/[R(1+\lfloor h(N-1)/Q\rfloor)])\).
The vector \((V_i=S\bmod q_i)_i\) is bijective with \(V\). Each \(V_i\) is a deterministic function of its local count vector \(C_i\). This gives the bound by subadditivity and the exact local maximum above.

More precisely the entire gap from the local maxima to the joint entropy splits into three nonnegative terms:
\[
 \sum_i[h\log m_i-\Lambda_h(m_i)]-H(V)
 =\sum_i\big(h\log m_i-\Lambda_h(m_i)-H(C_i)\big)
  +\sum_i H(C_i\mid V_i)
  +\big(\sum_i H(V_i)-H(V)\big).
\]
These are respectively the penalty for unequal local occupation probabilities, the ambiguity of a multiset given its *local* sum, and the residual dependence *between* charts after addition. They can be charged in addition to the permutation entropy loss. In particular almost saturating the bound cannot be achieved by moving all the forgotten order into dependence between charts: that dependence incurs the third charge rather than refunding the first two. Higher grouped-read robustness does not change the permutation loss under actual addition.

## Archive draws

* [Coupon board overlap](https://github.com/eliottcassidy2000/math/commit/a61f3f38544af6820d48e7eabfaba6c73235f92d) suggested using the exact binomial occupation law rather than discarding collisions only to leading order.
* [Ramsey endpoint fence and parity carriers](https://github.com/eliottcassidy2000/math/commit/4c6f0ca13528f249e22184129966ef727d4db0e3) suggested measuring the quotient by exactly what its permitted downstream read can see; here a local sum can erase more than the multiset.
* [Directional Brauer defect](https://github.com/eliottcassidy2000/math/commit/edeae555893950a4430aef6e196d819d1fa99b34) suggested keeping three distinguishable defect sources through comparison rather than folding all slack into one scalar.
