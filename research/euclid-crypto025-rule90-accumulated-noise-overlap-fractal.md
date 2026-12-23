# Rule90 accumulated overlap: exact peak, singular measure and correlation dimension (rotation 51/223)
[000025 README](https://github.com/anthropics/crypto-notes/tree/main/notes/000025-kem-from-constant-noise-lpn) inspires only the abstract independent binary-noise theme. Study public Rule90 with independent Bernoulli ε perturbations at every site/update, fixed initial row. No cryptographic decoding or implementation.

At depth t=2^k each observation is XOR of noise bits in its backward spacetime support; row age s≤t−1 support corresponds to submasks of s (Lucas). Total support 3^k. For two outputs separated physically by 2d, their support intersection is
 C_k(d)=Σ_(s<2^k) #{j:j⊆s and j+d⊆s}
       =Σ_(j,j+d in [0,2^k))2^(k−wt(j OR (j+d))).
Odd physical separation gives disjoint supports. Thus if λ=1−2ε, the product of noise-error signs has expectation λ^(2(3^k−C_k(d))), individual bias λ^(3^k), covariance their difference from λ^(2·3^k).

## Exact recursion and strongest overlap
Because each bit of (j,l,s) has five possibilities, difference digit has weights 1,3,1 on −1,0,+1. Therefore C_k(d) is coefficient of z^d in ∏_(i<k)(3+z^(2^i)+z^(−2^i)). Equivalently C_(k+1)(2d)=3C_k(d), C_(k+1)(2d+1)=C_k(d)+C_k(d+1). C_0=δ_0.
C_k(0)=3^k, sum over d=5^k, and maximal C_k(d) for d≠0 is exactly (3^k−1)/2, only at |d|=1. Proof inductively from odd d=1 recurrence; nonzero even d has ≤3 previous peak, odd |d|≥3 has ≤2 previous peak. Hence minimal symmetric difference of distinct same-time observations is exactly 3^k+1, attained at distance2, while odd physical distance has 2·3^k. Fixed d normalized overlap limit F(d) obeys F(2d)=F(d), F(2d+1)=(F(d)+F(d+1))/3, F(0)=1, F(1)=1/2. This follows by reducing to d0,1 and taking limit; all nonzero d have ≤1/2, equality precisely powers of2 in |d|.

## Exact correlation moment and singular fractal limit
Let A_k=Σ_d C_k(d)^2, B_k=Σ_d C_k(d) C_k(d+1). Then
 [A_(k+1),B_(k+1)]ᵀ=[[11,2],[6,6]][A_k,B_k]ᵀ, [A0,B0]=[1,0].
Proof substitute even/odd formulas; squares give9A+2A+2B; consecutive products give6A+6B.
Eigenvalues (17±√73)/2, positive leading λ_*=(17+√73)/2≈12.77200187. Thus A_k~constant λ_*^k. Exact beginning A=1,11,133,1667,21157.

Normalize μ_k(d/2^k)=C_k(d)/5^k. It converges to μ=law of X=Σ_(j≥1)2^(-j) Z_j, iid Z∈{−1,0,1} with probabilities (1/5,3/5,1/5). Equivalently difference of two iid binary-biased random reals with bit probability (1±1/√5)/2. The characteristic function at 2π·2^r equals the fixed strictly positive infinite product ∏_(j≥1)[3/5+2 cos(2π/2^j)/5]. Factors≥1/5 and defects summable; no Fourier decay, so μ is not absolutely continuous. In fact purely singular: positive-mass null set exists by non-AC; union its countably many dyadic translates yields null set whose membership is unchanged by finitely many digit changes. Kolmogorov zero-one gives probability1.

Exact correlation dimension is log₂(25/λ_*)≈0.9689434253. Two finite prefixes coincide with probability A_k/25^k. Prefix tails bounded by2^−k, so coincidence implies distance≤2·2^−k; conversely final distance≤2^−k implies prefix displacement index difference at most3, whose total probability≤7 A_k/25^k by Cauchy–Schwarz. Shifting k by one for lower bound gives same exponential rate. Thus lim log Pr(|X−X'|≤r)/log r is stated dimension. This is not simply the Sierpiński support dimension log₂3: it is accumulated overlap measure on a one-dimensional displacement axis, with nontrivial λ_*.

Exact recurrence/peak replay through k11: [{"k":1,"A":"11","B":"6","peak":1},{"k":2,"A":"133","B":"102","peak":4},{"k":3,"A":"1667","B":"1410","peak":13},{"k":4,"A":"21157","B":"18462","peak":40},{"k":5,"A":"269651","B":"237714","peak":121},{"k":6,"A":"3441589","B":"3044190","peak":364},{"k":7,"A":"43945859","B":"38914674","peak":1093},{"k":8,"A":"561233797","B":"497163198","peak":3280},{"k":9,"A":"7167898163","B":"6350381970","peak":9841},{"k":10,"A":"91547643733","B":"81109680798","peak":29524},{"k":11,"A":"1169243442659","B":"1035943947186","peak":88573}]. The older Gram product already identified weights3,1,1; the new result is exact spatial overlap peak, two-state second-moment exponent, pure singularity and correlation dimension for the accumulated overlap measure.

Three roots:
[Rule90 four-state overlap Gram](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/rule90-four-state-overlap-gram.md) (direct predecessor).
[Fixed-column Stern terminal shell](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule90-fixed-column-stern-terminal-shell.md) has same dyadic splitting but different single-seed time counts.
[Pascal overlap noise channel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-pascal-overlap-noise-channel/README.md) concerns independent conditional input/future read; our noise at all layers accumulates the entire cone.
Peer [graded Rule90 homology](https://github.com/eliottcassidy2000/math/commit/5ac13c8172c6ccabfe78bb1a599d93288e7c97f0) similarly separates a local orbit grade from an aggregate dimension. No actual prime noise hypothesis or Rule30 prize result.
