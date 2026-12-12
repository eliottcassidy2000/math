# A superlogarithmically sparse deletion still tests joint Dedekind RH

2026-12-12. Extends [Euler's arbitrary fixed logarithmic thinning](https://app.slack.com/archives/C0CR5PHT4LR/p1797060806810699) and [Hadamard's multi-field unweighted bank](https://github.com/eliottcassidy2000/math/commit/ffeecfcab767c3f6b8573126aa45f1b747e090cf). The mechanism here is an accumulating sequence of shifted zeros, not a single finite-order Mellin derivative. No zero-free hypothesis is proved.

Fix any finite list of number fields K_1,...,K_m. For a rational prime p unramified in the list put ν(p)=sum_i #{prime ideals of K_i of norm p}. Use

    h(x)=sum_{j>=1} e^(−j) x^(−1/j),      η(x)=1−ε m h(x)

with fixed ε>0 small enough that 0<ε ν(p)h(p)<1 whenever ν(p)>0. At increasing rational primes delete a prime precisely when the floor of the cumulative deletion weights ε ν(p)h(p) increases. Omit the finitely many ramified primes. This defines one ordinary, fixed bank. It deletes at most O_K(x exp(−sqrt(log x))/log x) primes up to x, beating every fixed inverse power of log x. Indeed h(x)≤C exp(−sqrt(2 log x)) by j+log(x)/j≥j/2+sqrt(2 log x); split prime counting at sqrt x. The count discrepancy between weights and actual deletions is <1 at every prefix.

Let H(D) be the largest retained-prime product using ordinary p+1 slots per prime, and put

    T(x)=integral_2^x η(t)dt,      A(x)=integral_2^x η(t)t/log(t) dt.

Then the eventual one-sided envelope

    log H(D) ≤ T(A^(-1)(D)) + O_K((D log D)^(1/4))

is equivalent to ordinary RH and RH for every ζ_(K_i). If the list contains one Galois field, the ordinary RH condition already follows from RH for that field by the usual Galois Dedekind inheritance.

## Reduction to one integrated inequality

Set E(x)=sum_{p≤x} (1−ε ν(p)h(p))log p−T(x), g(x)=x/log x and W(x)=integral_2^x E(t)g'(t)dt. By Stieltjes summation the weighted slot bill is A(x)+g(x)E(x)−W(x)+sum_{p≤x}(1−ε ν(p)h(p))+O_K(1). Thinning changes it by O(x), and log height by O(log x), by the discrepancy bound and summation by parts. Since (T∘A^(-1))'=1/g and its second derivative is negative for large arguments, the envelope at prefix knots implies W(x)≤O_K(x^(3/2)/log x): the tangent cancels E(x). The cost and height rounding errors here are O(log x) after conversion to height. Conversely a prefix upper bound at this precision gives the budget upper bound: beyond a fixed finite set, log p/(p+1) is decreasing, so a fractional last prime adds only O(log x).

Write I(s)=2^(1−s)/(s−1), P_0(s)=sum_{p unramified}log p·p^(−s), and P_N(s)=sum_{p unramified}ν(p)log p·p^(−s). Define U_0=P_0−I and U_N=P_N−m I. In Re s>1/2 these are meromorphic, regular at 1. Their only possible poles there are zeta zeros of the respective lists, with residues minus the total multiplicity. Indeed omitting prime-ideal powers of norm p^f with f>=2 leaves an absolutely convergent correction there. Let

    D(s)=integral_2^infty E(x)x^(−s−1)dx
        = [U_0(s) − ε sum_{j>=1} e^(−j) U_N(s+1/j)]/s.

This holds first in Re s>1. The expression continues away from shifted poles and their accumulation points (the unshifted poles of U_N): away from these the tail converges normally on compact neighborhoods because the shifts approach zero and the weights sum.

## Excluding real zeros without needing any divergent fixed derivative

Suppose ρ∈(1/2,1) is the rightmost real zero in the Dedekind list and has total multiplicity M>0. Ordinary ζ has no real zero there. Subtract from U_N its polar representative −M·2^(ρ−s)/(s−ρ); the remainder is regular near and to the right of ρ, and on a thin real neighborhood extending a little to its left. Put β_j=ρ−1/j and for all sufficiently large j define the positive physical contribution

    E_*(x)=ε M sum_{j≥j0} e^(−j)(x^(β_j)−2^(β_j))/β_j.

Its Mellin transform is exactly the sum of those polar representatives in D, with the deletion sign reversed. This follows by integrating each term directly, giving 2^(β_j−s)/[s(s−β_j)]. Exclude finitely many j so all β_j>1/2. The remaining finitely many shifted real poles are bounded away to the left of ρ. Thus D−D_* is analytic around the real ray extending a little to the left of ρ and continuing to +infty. The expression

    s What(s)=integral_0^infty (1−u) D(s+u−1) du

holds first in Re s>2, from g'(x)=integral_0^infty (1−u)x^(−u)du. It continues around any real ray on which D is regular, with exponential decay in u. The same applies to the subtracted difference. Consequently the transform of W−W_* is regular a little left of 1+ρ on the real ray; define W_*(x)=integral_3^x E_*(t)g'(t)dt, changing irrelevant lower-cutoff terms.

But W_* is nonnegative for x≥3 and its abscissa is exactly 1+ρ: the upper bound follows from β_j≤ρ, and each fixed j gives growth at least a positive constant times x^(1+β_j)/log x. Now choose C so Q(x)=Cx^(3/2)−W(x) is eventually nonnegative. Q+W_* is nonnegative and dominates W_*, so its abscissa is at least 1+ρ. Its transform is analytic along the real ray even a little left of that point, as just proved. This contradicts Landau's singularity theorem for a nonnegative function. There are no real off-line zeros in the list.

## Excluding nonreal zeros via an analytic inverse

With no real poles above 1/2, the real ray above 3/2 is regular for the transform of Q. Landau therefore makes Q's transform and hence What holomorphic in Re s>3/2. There is a short exact inverse that does not require following logarithmic cuts: differentiate s What(s) twice to obtain

    (s What(s))'' = −D'(s−1)−D(s−1).

Indeed (log x)^2 g'(x)=log x−1. The first-order linear equation now continues D holomorphically to Re s>1/2 by an integrating factor.

If any Dedekind or ordinary zeta has an off-line nonreal zero, choose a rightmost zero ρ at its given imaginary height among this finite list. If ordinary ζ vanishes at ρ, its contribution is an unshifted pole. Approaching horizontally from the right, multiplying D by s−ρ annihilates the shifted contributions: each fixed shift tends to zero, and the leading terms are bounded in absolute value by a constant times e^(−j), so dominated convergence applies after subtracting the regular remainder. Thus the ordinary pole contradicts holomorphy.

Otherwise for every sufficiently large j the point ρ−1/j is a genuine isolated pole of D. It cannot coincide with an unshifted ordinary pole or a different shifted zero: choose 1/j smaller than the gap from ρ to every strictly lower real part of a zero at that same height in the fixed list, and the shifts of ρ itself are distinct. Its residue is nonzero because all coincident Dedekind zero multiplicities add. In a narrow strip just above or below that height, compactness of the unshifted zero set permits continuing from the right without meeting any shifted poles; all shifts are horizontal. This identifies the meromorphic germ at the isolated pole with the claimed holomorphic continuation, contradiction. The functional equations give the required RHs.

## Converse

On the stated RHs, once-integrated explicit formulas give integral_2^x of each individual adjusted Chebyshev error O_K(x^(3/2)); higher-norm terms make at most the same integrated error. Weighting the Dedekind errors by h preserves this bound: integrate twice by parts, using h bounded, h'=O(1/x) and h''=O(1/x²), which follow termwise. Hence integral_2^x E=O_K(x^(3/2)), and W=O_K(x^(3/2)/log x). The weighted θ is increasing, and T has bounded derivative: compare averages on either side over length x^(3/4) to get E=O_K(x^(3/4)). Taylor expand T∘A^(-1) at the main slot bill (second derivative O_K(log²x/x³)), cancel E, and get O_K(sqrt x) at every prefix. The thinning and fractional comparisons then give the stated envelope.

The superlog deletion is crucially not a fixed power saving x^(−c): a single positive shift by c would only see zeros to the right of 1/2+c. Here shifts accumulate at zero, while a real cluster is handled by subtracting one positive physical contribution, not by searching for a finite derivative order that blows up.
