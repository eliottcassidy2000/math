# L302 labelled stopped-box Lq transport and stretched-log natural-density descent

Input: [exact subcritical stationary offset Lp theorem](https://github.com/eliottcassidy2000/math/commit/a3d96031bf97fc7dccc291a391fe7918f64cfea3), hence ultimately [Tao Proposition 1.14](https://www.cambridge.org/core/journals/forum-of-mathematics-pi/article/almost-all-orbits-of-the-collatz-map-attain-almost-bounded-values/1008CC2DF91AF87F66D190C5E01C907F) plus actual real-offset/integer-coefficient counting. We preserve the stopped clock and overshoot as branch labels and use Hölder rather than maximum density. No novelty claim.

Let α=(log₂3)/2 and γ_* = ln(1/α)/(ln2+ln(1/α))=0.25124553015587425. **Theorem.** For every 0<γ<γ_* there exist c,C,η>0 so that except for O(X exp(−c(ln X)^η)) positive integers n≤X, an actual positive iterate y on either q=3 sign rail has ln y≤C(ln n)^(1−γ). This improves the preceding exp(O(ln n/(ln ln n)^γ₀)) bound, not polylog, arbitrary slow f, or Collatz convergence.

## 1. Recorded clock AND overshoot give a bounded Lq density on their own physical box

Fix 1<q<2. The finite residue densities satisfy sup_m||f_m||_q≤||f||_q<∞ by conditional expectation contraction. Take μ_M uniform positive odds x<2^M, g=floor(M^ξ) with 0<ξ<1, B=M−g, and stop at the first Syracuse S_τ≥B. Reject τ outside (.5±ε₀)B and overshoot O=S_τ−B≥g. Uniform bad mass ≤C exp(−c M^ξ), by stopped fair renewal τ=1+Bin(B−1,1/2), overshoot geometric0. In the physical finite box the event O≥g is exactly the bad crossing of available precision, which is decidable from the available tape. Every retained branch S=B+O≤M−1 has each whole valuation word's iid mass and N=2^(M−S−1) equally likely ranks.

For ONE fixed pair (τ,O), choose M'=ceil(M−S+τ log₂3+2). The actual endpoint X is odd and positive; its initial term≤2^(M−S)3^τ, unsigned offset≤(3/2)^τ, so it fits this box. For every fixed X each complete word has at most one rank. X mod3^τ equals that word's actual residue offset because the initial term vanishes. Summing compatible stopped words only deletes terms from the unconditional τ-offset law. Thus ν₀({X})≤μ_offset,τ(X mod3^τ)/N. Divide by uniform mass 2^(1−M') to obtain g₀(X)≤8 f_τ(X mod3^τ). The odd box contains at least one full residue period of size3^τ, and its uniform class masses are at most (1+1/4)/3^τ. Hence ||g₀||_(L^q(μ_(M')))≤K_q uniformly in EVERY M,τ,O branch. The minus density is the mirrored plus density. Overshoot cancels because M' is labelled, not a common worst-case box. No conditional offset mixing is assumed.

For constants ρ_min<α<ρ<1 sufficiently close to α, choose ε₀ small. For all large M every retained M' satisfies ρ_min M≤M'≤ρ M, since g=o(M) and τ=(.5±ε₀)(M−g).

## 2. Hölder ladder on one deterministic branch

Input subprobability density F relative to μ_M has ||F||_p≤L_p. For fixed branch and deterministic output, g(y)=g₀(y) E_[μ_M](F | endpoint=y,branch). Define conditional value zero where g₀=0. Jensen integrated against ν₀=g₀μ_(M') bounds the p-th moment of that conditional value by ∫F^p dμ_M. For 1≤r<p, Hölder yields

    ||g||_r^r ≤ ||F||_p^r ( ∫g₀^[1+(r−1)p/(p−r)] dμ_(M') )^((p−r)/p).

Set bracket exponent q, equivalently r=pq/(p+q−1). Therefore

    ||g||_r ≤ ||F||_p K_q^(1−1/p),
    1−1/r = (1−1/p)(1−1/q).

This includes p=∞ by direct domination. Let β=1−1/q. Start p₀=∞, norm1. Along a labelled path of j branches, 1−1/p_j=β^j and density norm ≤K_q^(Σ_(i<j)β^i)≤K_q^q. Uniformly in j. No independence or density renormalization of branch sublaws. Each next bad event along this path loses at most K_q^q [C exp(−cM_j^ξ)]^β^j ≤ C' exp(−c β^j M_j^ξ) by Hölder on the actual rejected input set.

## 3. Logarithmically many labelled stops

Take J=floor(t ln M), with 0<t<ξ/[ln(1/β)+ξ ln(1/ρ_min)]. All path scales obey ρ_min^j M≤M_j≤ρ^j M, remain polynomially large. At each stage at most (M+1)^2 labels (τ,O), so total labels exp(O((ln M)^2)). Uniformly j≤J,

    β^j M_j^ξ ≥ M^ξ(β ρ_min^ξ)^J;
    exponent in M = ξ−t(ln(1/β)+ξ ln(1/ρ_min))>0.

The union bound over all labelled sublaws and J stages costs exp(O(ln²M)), negligible against exp(−cM^η). Crucially these reference branch densities are unnormalized; no division by small branch probability is made. Last scale M_J≤ρ^J M=O(M^(1−t ln(1/ρ))). Achievable γ=t ln(1/ρ) approaches γ_* as q→2 from below, ξ→1 from below, ρ_min,ρ→α, and t approaches the strict upper bound. Given any γ<γ_*, fix parameters strictly inside that range. Some η>0 remains.

On dyadic shells the same bound holds with M comparable to ln n. Sum shells, treating those below sqrt X separately, and for even starts reduce to odd part and sum geometric factors (large initial even valuations have total ≤sqrt X). This gives the claimed exceptional count and actual height. No statement about post-barrier orbit.

## Relation to earlier restarts

Earlier bounded-deficiency transport rejected fine clock deviations and required a backward square-loss hierarchy; the [near-critical subpower result](https://github.com/eliottcassidy2000/math/commit/d1a8f9795b02d94e7fae897529c82fe1597c66c9) attained exp(O(ln n/(ln ln n)^γ₀)). Here joint real/3-adic offset counting supplies Lq, labelled rank geometry transports it uniformly, and Hölder pays a geometric exponent degradation with bounded norms. This allows logarithmically many stops without independent fresh seeds. Neither weak L² nor pointwise boundedness is claimed. The critical fixed-integer shift overlap question and the exceptional positive integers remain separate.
