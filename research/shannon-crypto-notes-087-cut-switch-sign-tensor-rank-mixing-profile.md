# Cut-switch sign tensors: exact rank frontier and two-bit walk mixing profile

Source overview: https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000087-pke-from-ro-needs-quantum-key/README.md. Transfer only the abstract sign-vector superposition and copy averaging; this is a finite spectral/random-walk theorem, not a cryptographic procedure or attack.

On n>=3 named vertices let independent uniform signs s_i. In the N=binom(n,2)-dimensional real edge space define normalized sign vector ψ_s with coordinate s_i s_j/sqrt N on edge {i,j}. Let R_t=E_s |ψ_s^⊗t><ψ_s^⊗t| be its t-copy average Gram operator. One may equally work with ordinary real rank-one tensors; no quantum protocol needed.

## Exact spectrum and rank
Index the tensor basis by ordered t-tuples of edges. Their product sign is determined by parity vector y=Σ(e_i+e_j) mod2. Averaging the outer product over signs gives a block of all ones scaled N^(-t) for each parity y, with zero between different parities. Thus the nonzero eigenvalues are exactly P_t(y), the distribution of the endpoint parity of t iid uniform edges. Multiplicity is one per occupied y. The rank for t1 is binom(n,2). For t>=2 it is
    Σ_{j=0}^{min(t,floor(n/2))} binom(n,2j).
To achieve weight2j>0 use j disjoint edges; if one extra edge needed for parity of length, replace one chosen edge by a two-edge path through a third vertex (repetitions permitted across the entire word); pad remaining even difference by repeated pairs. Zero is attained by repeated pairs for even t or a triangle then pairs for odd t>=3. Hence rank reaches the whole 2^(n−1) even-parity register at t>=max(2,floor(n/2)). At n4 rank6→8; at n5 rank10→16. Ten here is the single-edge rank, not the ten metagraph nodes. Entropy of R_t equals Shannon entropy of P_t, and purity equals collision probability of two endpoint parity words.

## Exact spectral mixing and cutoff profile
A character indexed by vertex subset of size k evaluates one step with expectation
    ρ_k=1−4k(n−k)/(n(n−1)).
Therefore for y of weight w the exact eigenvalue is 2^(−n)Σ_k Krawtchouk_k(w) ρ_k^t. Uniform law U on even binary words. Its chi-square discrepancy is
    χ²(P_t||U)=(1/2) Σ_{k=1}^{n−1} binom(n,k) ρ_k^(2t).
This follows from Parseval since the all-ones character is trivial on even words and every character appears twice in the full F2^n labeling.

At t=floor((n/8)(log n+c)) for fixed real c, n→∞,
    χ²(P_t||U) → exp(exp(−c))−1.
Proof. Symmetry k,n−k cancels the half except possible middle term. For each fixed k>=1, binom(n,k)ρ_k^(2t)→exp(−ck)/k!. For k<=n/log² n, positive eigenvalues satisfy ρ_k<=exp(−4k(n−k)/(n(n−1))), so bound summands by C_c^k/k! uniformly. For n/log² n<k<=n/2 and positive eigenvalue, same estimate gives exponent at most −(k/2)(log n+c−o(1)), while binom(n,k)<=(en/k)^k<=(e log² n)^k; sum vanishes. Negative modes satisfy |ρ_k|<=1/(n−1), whose total contribution <=2^n(n−1)^(-2t)→0. Dominated convergence yields the exact series. In particular this establishes an L² mixing window of width order n at (n/8)log n; total variation upper bounded by half the square root, but no sharp TV profile claimed. The rank has already saturated at linear t, so full support is strictly earlier than uniform amplitudes.

## Three archive roots
- [bsd-packed-cut-cumulative-count-mincut.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bsd-packed-cut-cumulative-count-mincut.md): the packed cut cumulative lift preserves actual signed edge sums; here averaging sign tensors identifies the endpoint parity classes exactly.
- [cyclotomic-clock-cut-exact-denominator-towers.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclotomic-clock-cut-exact-denominator-towers.md): clock averaging can lose divisibility levels even when count unchanged; our rank can be full while spectral distribution still nonuniform.
- [colored-gauge-cuts-order13-tap-budget.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/colored-gauge-cuts-order13-tap-budget.md): raw physical taps and returned bits differ as resource counts; copies and occupied parity classes likewise have distinct saturation and mixing thresholds.

Peer connection: the new all-grade corank chain diagonalization shows how marking survivors shifts an exact spectrum. Our two-bit cut walk gives another exact eigenbasis and a different universal profile (double exponential). It is a pure random-walk statistic and not a cryptographic or arithmetic result.
