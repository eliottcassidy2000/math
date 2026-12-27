# L302: exact strong Rényi integrability threshold at two

The actual stationary Syracuse residue density f belongs to L^p(Z₃) for every 1≤p<2 and to no L^p for p≥2. This closes the subcritical positive-order Rényi question left in the [unit-density and critical L² theorem](https://github.com/eliottcassidy2000/math/commit/d1a8f9795b02d94e7fae897529c82fe1597c66c9). Weak L² and its fixed-shift overlap criterion are NOT resolved. Credit [Hadamard's explicit oscillation-only countermodel](https://app.slack.com/archives/C0CR5PHT4LR/p1798349443809979) and [critical Lorentz/renewal reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1798350826126959). The new proof uses literal integer affine coefficients and real perpetuity tails, not an inference from Tao's oscillation estimate alone.

Use plus q=3 and iid valuations G_i~Geom₁(1/2), total S_d, proper sums S_i with S_0=0. Define integer
`C=Σ_(i=0)^(d−1) 3^(d−1−i) 2^S_i.`
The ordinary real offset is W=C/2^S_d, while its residue modulo3^d is exactly Tao's random Syracuse offset (reverse the iid valuations). A word's probability is 2^−S_d. Let f_d be its density relative to uniform mod3^d, lifted to Haar Z₃. By [Tao, Proposition 1.14](https://www.cambridge.org/core/journals/forum-of-mathematics-pi/article/almost-all-orbits-of-the-collatz-map-attain-almost-bounded-values/1008CC2DF91AF87F66D190C5E01C907F), ||f−f_d||₁=O_A(d^−A) for every fixed A.

## 1. Integer interval counting at a fixed halving total

At fixed d AND S_d, C determines the entire word: the first proper sum is v₂(C)=0; subtract its signed odd coefficient 3^(d−1), then read the next valuation, subtract and repeat. Strictly increasing proper sums ensure unique least valuation at every nonzero step. After recovering S_0,...,S_(d−1), the last halving count is recovered from S_d. No claim of injectivity across different d or unspecified S_d.

Choose constants log₂3<c<2<C₀, restrict to cd≤S_d≤C₀d (failure ≤exp(−c₁d) by geometric-sum Chernoff), and restrict W≤T. For any prescribed offset residue r modulo3^d, and any fixed S in that range, the possible integers C satisfy C≡2^S r mod3^d and 0≤C≤T2^S. There are at most T2^S/3^d+1 of these integers, each corresponding to at most one word, with mass 2^−S. Summing over the O(d) totals gives the lifted good subprobability density b_(d,T):
`0≤b_(d,T)≤K d T + 3^d Σ_(S≥cd)2^−S ≤ K d T+K exp(−c₂d).`
The hidden total is explicitly paid by d; there is no mixing hypothesis for the whole affine map. The finite exact arithmetic count is the same injective coefficient mechanism that gave [exponential deep-valuation suffix sparsity](https://github.com/eliottcassidy2000/math/commit/dd5214502ba922c82468f00e85b2d2672f34f72d).

## 2. Real perpetuity has uniform moments below one

Let A_i=3·2^−G_i>0. E A_i=3Σ_(k≥1)4^−k=1, and A_i is nonconstant. Reversing the d iid valuations gives the real identity in distribution
`W=(1/3)Σ_(j=1)^d ∏_(i=1)^j A_i.`
For every 0<s<1, E A_i^s<1 by strict concavity. Since (sum u_j)^s≤sum u_j^s for positive u_j,
`sup_d E W^s ≤ 3^−s E[A^s]/(1−E[A^s]) <∞.`
Thus ||f_d−b_(d,T)||₁ ≤ exp(−c₁d)+C_s T^−s. This argument does not assume independence between C modulo3^d and its real size; retaining both coordinates is the point.

## 3. Transfer the smooth cap at a polynomially growing trit depth

For a large density threshold H take d=floor(H^ε) for fixed 0<ε<1, T=H/(4K d). The displayed good cap is ≤H/2 for large H. On {f>H} we have f≤2(f−b_(d,T)). Consequently
`∫_{f>H} f ≤ 2||f−b_(d,T)||₁ ≤ C_s H^(−s(1−ε)) + O_A(H^(−Aε))`
after absorbing exponential tails. Divide by H to get Haar{f>H}≤C H^(−1−s(1−ε)) if A chosen larger than s(1−ε)/ε. Since s can approach1 and ε can approach0, for every fixed p<2 choose them with p<1+s(1−ε), then integrate the tail by layer cake. This gives f∈L^p and sup_d||f_d||_p≤||f||_p by martingale contraction. More generally for every p<2 and any Lorentz secondary index q>0 one obtains L^{p,q} from a slightly higher exponent below2.

At order2, the exact diagonal/off-diagonal recursion [already proved](https://github.com/eliottcassidy2000/math/commit/d1a8f9795b02d94e7fae897529c82fe1597c66c9) forces E_d=∫f_d²≥c d and f∉L², hence no higher L^p. Hadamard's named-overlap argument further excludes finite Lorentz L^{2,q}, q<∞. The weak-L² endpoint remains equivalent, via the implicit renewal ledger discussed by the peer, to finiteness of the weighted sum of fixed INTEGER-shift overlaps Σ_{j≥1}4^−j C(j). Our method gives Haar tail O_ε(H^(−2+ε)) for each ε>0 but not a uniform constant as ε→0; the d factor and unknown constants in Tao's smoothing prevent the critical upgrade.

Minus-rail offset is a reflection, so all its integrability conclusions coincide. This is an actual stationary residue density theorem, not total variation of the complete random affine map, not a restart at absolute endpoint height, and not ordinary integer Collatz convergence. 
