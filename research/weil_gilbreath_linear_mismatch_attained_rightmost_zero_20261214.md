# Linear anchored mismatch under an attained rightmost zero, without assuming RH

Let χ be the primitive real character modulo 4, and let b be the half-gap parity word of consecutive odd primes, beginning at 3. Suppose the supremum β of the real parts of the nontrivial zeros of L(s,χ) is attained by a zero. Then the anchored word and its shift by P disagree within O(P) entries, uniformly for positive integer P. This hypothesis includes the mod-four RH, but also allows off-line zeros if a rightmost one exists. It neither assumes nor establishes that such a maximum exists unconditionally. This extends [the mod-four RH linear mismatch transfer](https://github.com/eliottcassidy2000/math/blob/17e3608a26faafc13c4d423cc9b1b8736ad96faa/research/gilbreath_mod4_rh_linear_dyadic_mismatch_20261214.md): a rightmost zero itself supplies the local mass in place of the square term when β>1/2.

## 1. A uniformly detectable local spectral component

Write A(x)=Σ_(p≤x)χ(p), E_β(e^y)=y e^(−βy)A(e^y). The functional equation and nonvanishing on Re(s)=1 give 1/2≤β<1 under the hypothesis. The explicit formula for Ψ(x,χ), interpreted first distributionally after integrating in x, and then differentiating, gives

    e^(−βy) Ψ(e^y,χ) = −Σ_ρ e^((ρ−β)y)/ρ + decaying terms.

On every fixed-length interval [a,a+L] the series has bounded L² uniformly in a≥2. Indeed, translate a smooth majorant to a and write t=y−a. Each term has amplitude e^((Reρ−β)a)≤1 in modulus. Integrating the product of any two terms by parts in t gives a cross-weight O_L((1+|Imρ−Imρ'|)^−2), uniformly in their real parts. The square sum of the frequency-bin masses Σ_(k≤Imρ<k+1)|ρ|^−1 is finite by the O(log(2+|k|)) bound on unit zero counts. Convolution with the summable cross-weights gives a uniform L² tail bound as the frequency cutoff grows. This justifies both the local function and the following limiting operation: on [a,a+L], the zeros strictly left of β contribute o(1) in L² as a→∞, by first truncating in frequency and then using exponential decay for each of the finitely many off-line terms. **A gap to the second-largest real part is not needed.**

Prime squares contribute −1 to E_β if β=1/2, and o(1) if β>1/2; prime cubes and higher powers are o(1). This follows from the ordinary PNT applied to the square term and the trivial bound for higher powers. To replace normalized θ_χ by E_β, use partial summation: if g(z)=e^(−βz)θ_χ(e^z), the extra term is y∫_(log 2)^y exp(−β(y−z)) g(z) dz/z². Its local L² norm is O_L(1/a) on [a,a+L], by the bounded unit-interval L² norm of g and the exponential kernel (z<a/2 contributes exponentially little). This is the same explicit-formula architecture as the [prime-race normalization of Rubinstein–Sarnak](https://www.tandfonline.com/doi/abs/10.1080/10586458.1994.10504289), with the rightmost line retained instead of assuming all zeros lie there.

Thus E_β on [a,a+L] is the sum of the pure rightmost-line frequency series, the constant −[β=1/2], and o(1) in L². At β>1/2 pick the frequency γ0 of any rightmost zero; its coefficient is minus its multiplicity divided by that zero, hence nonzero. At β=1/2 use γ0=0, whose coefficient is −1: L(s,χ) is the strictly positive alternating Dirichlet beta series on the real axis s>0. Choose w≥0 smooth, supported in (0,1), with integral one. Pair against L^−1 w((y−a)/L)e^(−iγ0 y). At the selected frequency the contribution is its exact nonzero coefficient. For other frequencies, the total absolute contribution tends to zero as L→∞ by Fourier decay, the unit zero count, and the fact that distinct zeros on the selected line have distinct frequencies once multiplicities are combined. Phases in a have modulus one, so choose a **fixed** sufficiently large L working uniformly in a. For all sufficiently large a this proves

    ∫_a^(a+L) |E_β(e^y)| dy ≥ cL                 (c>0).

This lower bound does not assert a signed bias when β>1/2.

## 2. Bounded race energy transfers to prime ranks

Let S(n)=Σ_(i≤n)χ(p_i), p_i the odd primes. For U near X/log X write K(U)=U^β (log(2U))^(β−1). The local L² bound just proved transfers to

    Σ_(n≤U) |S(n)|² ≪ U K(U)².

Here thicken each prime in [X,2X] to [p,p+H] with H=floor(X^(1/3)). The race changes by at most H+1. Brun–Titchmarsh gives overlap O(H/log X); the ordinary PNT relates X and U; and H=o(X^β/log X). Summation of dyadic intervals yields the bound. For the reverse transfer use the unconditional [almost-all short-interval PNT in Saffari–Vaughan, Lemma 5](https://www.numdam.org/articles/10.5802/aif.649/). For almost all x∈[X,2X], average |A(p)| over primes in [x,x+H] to bound |A(x)| up to H+1. Integrate and interchange the sum; each prime is counted over length at most H. The exceptional set contributes o(1) to ∫|E_β| dx/x by local L² and Cauchy–Schwarz. Thus

    ∫_X^(2X) |E_β(x)| dx/x ≪ (1/(U K(U))) Σ_(cU≤n≤CU) |S(n)| + o(1)

for absolute fixed buffers c,C. These are two different transfers: an upper multiplicity around primes and an almost-all lower multiplicity around x.

## 3. A long exact period would flatten that local component

If the half-gap bits have period P on an initial prefix, the prime signs have period Q=2P there, since advancing P signs multiplies the sign by a constant. Suppose the signs are Q-periodic through N=B³Q for a large fixed B. Put m=S(Q)/Q and R(r)=S(r)−mr, 0≤r<Q. Then S(n)=mn+R(n mod Q) on the prefix. Taking differences at a multiple of Q comparable to N/4 and using the rank energy yields |m|≪K(N)/N. The rank energy again gives Σ_(r<Q)|R(r)|²≪Q K(Q)². Hence the average of |S(n)| over any fixed-factor rank window at index U≥Q inside this prefix is ≪ U K(N)/N+K(Q).

On the real window corresponding to ranks BQ to B²Q, the normalized race integral on each dyadic subinterval is consequently bounded by

    O_β(B^(−(1−β)) + B^(−β)) + o(1),

with B fixed while Q→∞. Indeed, divide the rank average by K(U); the two terms become (U/N)^(1−β) and (Q/U)^β up to bounded log ratios. The number of subintervals is O(log B), and the logarithmic length is log B+o(1). Choose B so large that this total upper bound contradicts the fixed-window lower bound from §1, tiled along the window. For finitely many bounded P, an infinite exact period would make S(n) bounded by the mod-four PNT, contradicting the same lower bound. Increasing the implied constant absorbs them.

Combining with [the short-interval height-five timing bound](https://github.com/eliottcassidy2000/math/blob/7a1b4db1d2cfa2ef68979b90430b6214f276d9a6/research/ramanujan_gilbreath_height_five_white_blackout_short_intervals.md) now excludes all sufficiently late height-five arrivals under this weaker condition, but supplies no numerical cutoff and no assertion about other origins. The unresolved spectral alternative is an unattained supremum: a drifting family of frequencies, rather than one fixed nonzero rightmost coefficient. The proof uses the same distinction as the [archived fixed-mode local norm](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/nemenyi_even_carousel_projective_square_optimal_local_deletion_20261212.md) and [carry-face anchor](https://github.com/eliottcassidy2000/math/blob/bd9db336f3d6ea76b086c22e9460f0f86ef403e8/research/weil_gilbreath_anchored_face_floor_equality_classification_20261214.md): a retained fixed component gives a witness that an aggregate upper bound alone cannot provide.
