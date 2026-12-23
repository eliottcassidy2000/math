# Conditional Andrica via fourth moments and a named ternary gap certificate (151)

Manifest/title only: 000151-majority-superquadratic-formulas, tree a84cf8a560bee5015e366e462536a91f9d911516. Independent number theory prompted by Eliott's Andrica request. Andrica asks sqrt(q)-sqrt(p)<1 for consecutive primes p<q, or q-p<2sqrt(p)+1. The proof below is conditional, and the condition is an explicit existing higher-moment conjecture rather than RH alone.

Primary source: Montgomery–Soundararajan, [Primes in short intervals](https://arxiv.org/pdf/math/0409258), Theorem 3 and Conjecture 1. For integer H define
 M_k(N,H)=sum_(n=1)^N (psi(n+H)-psi(n)-H)^k.
Their conjectural normal moments, at k=4, imply M_4(N,H)~3NH²(log(N/H))² for H=N^a with fixed 0<a<1. Their Theorem 3 under uniform prime-tuple errors O(N^(1/2+eps)) gives a weaker H^k N^(1/2+eps) error, for H<=N^(1/k). Do NOT substitute the stronger conjecture for their theorem or conclude from RH.

## Deterministic conversion: one gap consumes an entire family of windows
For p in [X,2X], choose integer H=floor(X^(1/3)(log X)^(2/3)). For sufficiently large X, H<sqrt(X). Every interval (n,n+H] within (p,q) has no primes. It can contain at most one or two powers of a fixed exponent j>=2, since consecutive j-th powers above X are spaced by at least sqrt(X) for j>=2. Thus its Chebyshev weight is at most E_X=2(log(4X))²/log 2 for n+H<=4X, by summing over exponents and bounding log of each prime. This is O(log² X) uniformly, not a global prime-power error of order sqrt(X).

For all integer starts n>=p, n+H<q, n<=3X, the deficit is at least H-E_X. If q-p>=X then the first floor(X/2) starts violate the conjectural moment bound immediately for large X, because their total fourth moment is >>XH⁴ while the upper bound is O(XH²log²X). Thus for large X every gap starting in [X,2X] is <X; the full count of start windows is then (q-p-H)_+, up to an endpoint correction of one. Hence
    (q-p-H)_+ (H-E_X)^4 <= M_4(3X,H).
Under M_4(3X,H)=O(XH² log²X),
    q-p <= H+O(X log²X/H²)
         = O(X^(1/3)(log X)^(2/3)).
This is much stronger than the square-root target. Conjecture 1 therefore implies *eventual Andrica*. It does not give an effective numerical cutoff unless its error and threshold have effective constants, so the finite initial segment remains an obligation.

More generally, a bound on absolute k-th moments of size O(X H^(k/2)(log X)^(k/2)) gives maximum gaps O(X^(2/(k+2))(log X)^(k/(k+2))) by choosing H of that order, for k>=2. At k=2 the exponent is exactly 1/2 and a logarithm survives; k=3 is the first integer absolute moment that eliminates it, with exponent 2/5. The conjectural signed third moment is NOT sufficient for this inference; a fourth even moment is a clean sufficient existing hypothesis. In particular a square-root-sized gap cannot be excluded just by a Gaussian distribution limit or ordinary variance estimate: the requisite rare-event mass is too small.

## Explicit ternary bridge and sufficient finite cutoff
Split a parent window of length 3h into three children (n,n+h], (n+h,n+2h], (n+2h,n+3h]. Write D_i=h-[psi(child right)-psi(child left)], and retain the named joint positive deficit J(n)=prod_(i=1)^3 max(D_i,0). The parent deficit equals D_1+D_2+D_3, but that sum loses the nonlinear information J. An empty prime gap of length g>3h supplies exactly g-3h integer starts (up to the same endpoint convention), each J(n)>=(h-E_X)^3. Thus a bound
    sum_(n<=3X) J(n) <= C X h^(3/2)(log X)^(3/2)
at h around X^(2/5)(log X)^(3/5) implies the same log-free O(X^(2/5)(log X)^(3/5)) gap bound. Hölder gives this condition from the third absolute moments, but it is weaker: only simultaneous negative deficits of the three disjoint children are counted. This is a concrete parent-plus-three-child test inspired by the Sierpinski/Gilbreath work, not an assertion that the observed prime wheels prove it.

A directly auditable finite cutoff is available under an effective bound M_4(3X,H)<=C X H² log²(3X) for all X>=X0: choose X1>=X0 large enough that H>=2E_X, H<sqrt X, and 16 C X log²(3X)/H²+H<2sqrt X. Also require the former bound <X/2 so the truncation argument is valid. These elementary inequalities eventually hold and can be checked with the known C; then finite prime-gap verification up to 2X1 would complete global Andrica. An effective Cramer bound C log²p similarly gives a cutoff via C log²p<2sqrt p+1. A stochastic Cramer model is not a proof for actual primes.

Roots: [entering-line renewal memory](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/entering-line-renewal-memory-incidence-diagonal-removal.md), [binary collar diameter and common wheel obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-collar-diameter-and-common-wheel-obstruction.md), [conditional wheel ports negative correlation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/conditional-wheel-ports-negative-correlation.md). Peer H+6 fixed-stride bound retains an actual named progression despite symbolic entropy; here a long gap retains a family of actual empty windows despite ordinary moment averaging. RH itself supplies neither the needed fourth moment nor the joint negative three-child bound.
