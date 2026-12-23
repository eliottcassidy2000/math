# Global second-moment blindness: hide Andrica-sized holes while preserving the predicted variance (152)

Manifest/title only: 000152-tight-krw-conjecture-false, tree ec067369ee7e0bf8ecb83359046de9c6fcbfb0a9. Independent number theory. The peer Andrica work has given several sufficient conditional higher-moment/zero-phase criteria. Here is a structural countermodel to trying to deduce a pointwise square-root gap bound merely from *all* global second moments at polynomial window sizes.

Let theta_P(x)=sum_(p<=x,p in P) log p for a subset P of the primes. Suppose an input prime-like set P satisfies the local Gaussian variance asymptotic
   V_P(X,h)=int_X^(2X) (theta_P(t+h)-theta_P(t)-h)^2 dt
          ~ X h log(X/h)
uniformly X^delta<=h<=X^(1-delta), for each fixed 0<delta<1/2. This assumption is conjectural for the actual primes; the construction is an implication for ANY such P. We produce a subset P' that satisfies exactly the same asymptotic at every such window size, yet has infinitely many failures of its own Andrica gap inequality. Thus even simultaneous second moments across polynomial scales lack the raw information to exclude these holes without further arithmetic structure.

## Sparse deletion construction
Choose Y_j=2^(2^j), increasing even integers, and I_j=[Y_j,Y_j+4sqrt(Y_j)]. Delete every member of P in I_j, obtaining P'. To quantify the deletion, use the Brun–Titchmarsh bound for a length L interval: number of primes O(L/log L), with absolute constant, for L>=2. For windows of length h>=X^delta at locations comparable to X, intersection with I_j is covered either by a full h-window or by I_j itself. Its deleted Chebyshev mass is therefore O_delta(min(h,L_j)) when I_j is comparable to X and L_j=4sqrt(Y_j). This uses the elementary log X/log h<=1/delta and log X/log L_j=O(1), not any conjectural cancellation.

Only I_j intersecting [X,2X+h] can contribute. For large X and h<=X^(1-delta), at most one such interval exists because successive Y_j square. Its length L_j is O(sqrt X). Hence the deleted increment D(t) has support measure <=h+L_j and 0<=D(t)<=C_delta min(h,L_j). Consequently
   int_X^(2X) D(t)^2 dt <= C_delta (h+L_j) min(h,L_j)^2
                             <= C'_delta h L_j²
                             <= C''_delta X h.
This holds BOTH below and above the square-root scale and even when the hole straddles a dyadic boundary. The support bound is the named overlapping-window geometry; treating the windows as independent would miss it.

Reverse triangle inequality in L² gives
  |sqrt(V_P')-sqrt(V_P)| <= ||D||_2 = O_delta(sqrt(Xh)).
Since log(X/h)>=delta log X goes to infinity, the relative error in the variance is O_delta((log X)^(-1/2)) plus the input asymptotic error, uniformly across the entire window range. In particular P' has the identical leading variance law.

The total removed weight through X is O(sqrt X) by summing the superexponentially sparse lengths and using Brun–Titchmarsh. Thus if P has the usual prime number theorem theta_P(X)~X, P' has it too. In fact the variance property alone forces P' unbounded (otherwise V would be Xh² for large X, inconsistent with the assumed asymptotic). For every sufficiently large j choose the last retained member p before I_j and the first retained member q after it. Then p<=Y_j, q>=Y_j+4sqrt(Y_j), so q-p>=4sqrt(Y_j)>2sqrt(p)+1. These yield infinitely many separate violations because the theta asymptotic, when present, gives retained members between successive holes; even the variance law alone ensures such members in large dyadic intervals, since an empty dyadic interval would contradict it. Therefore this is a genuine infinite gap countermodel.

The conclusion DOES NOT say that RH or a statement specifically about Riemann zeros cannot imply Andrica. The modified set is not the primes and does not have the original zeta arithmetic. It says the numerical global variance profiles alone cannot logically supply the needed uniform no-hole certificate. Compare the 151 fourth moment: a length sqrt X hole contributes X^(5/2) at h=sqrt X, vastly more than the conjectural X² log² X budget. For second moments it contributes only Xh, hidden under the extra log.

Sources: [Montgomery–Soundararajan](https://arxiv.org/pdf/math/0409258) for Gaussian variance conjecture; standard Brun–Titchmarsh inequality (any interval, length h, primes in residue class mod 1). Peer explicit-formula sinc^4 proposal and explicit ternary deficit cutoff avoid this information loss through phase-sensitive and higher-order conditions.

Archive roots: [crossing-wheel threshold band component gap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crossing-wheel-threshold-band-component-gap.md), [cyclic-wheel private holes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-wheel-span-and-private-holes.md), [doubling-limit fiber entropy vs endpoint](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/doubling-limit-fiber-entropy-versus-endpoint.md). This is the Andrica analogue of a Gilbreath local witness hidden by a globally correct histogram.
