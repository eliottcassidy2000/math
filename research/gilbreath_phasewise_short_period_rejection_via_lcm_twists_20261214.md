# Many Rule 90 phases reject their own short periodic templates

Start from [the mixed-phase footprint](https://github.com/eliottcassidy2000/math/blob/fe6536fb2475c5f42ab0e75b28b07359cf5f7780/research/gilbreath_near_dyadic_distinct_mixed_phase_floor_20261214.md), the [suffix-robust sign test](https://github.com/eliottcassidy2000/math/blob/0698e03062b7d82aa249c658abf597ba2dd864b7/research/gilbreath_prime_sign_hamming_distance_from_periodic_templates_20261214.md), and the [exact dyadic shift atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/gilbreath-dyadic-shift-first-mismatch.md).

Let x be the mod-4 sign bits on the odd primes. For a polynomial Q dividing 1+S^D over F2 write y=Q(S)x and R=(1+S^D)/Q, with W=|supp R|. Regard a phase as the finite list of y values at starts in one fixed residue modulo D, read in jumps of D.

**Theorem.** Fix 0<=u<v<=1 and delta,epsilon>0 with u<v-delta. For all sufficiently large D in [N^u,N^(v-delta)], at least a constant times \(D^{\beta-\epsilon}/W\) phases on [N^u,N^v] fail to have **any** period of length at most \(c\log D\) in their own stride-D coordinate. Each phase is allowed to choose its own period, initial pattern and phase origin. The positive constant c may depend on the fixed parameters; beta is the fixed mod-4 Dirichlet zero supremum and one may put beta=1/2 unconditionally. In particular W=1 at row depth D-1 and W=2 at rows of depth D-1-2^j. This is stronger than requiring both bits in each counted phase, but does not imply all short words occur or say anything about the integer heights at those sites.

## Period conversion, with bad columns paid only once

For any positive L, allow each good phase to have period dividing L in stride-D time. Let P be the remaining phases. Choose a global template c for y of period LD by repeating each good column in its own phase; use an arbitrary column on P. On any observed sign interval containing M ranks, the comparison
\[
x_{i+D}+x_i=(Rc)_i+(R(y-c))_i
\]
has an LD-periodic twist \((Rc)_i\) unless i lies in the modular footprint \(P-\operatorname{supp}R\) modulo D. Only usable starts, whose underlying sign inputs are inside the interval, are required. Along each residue chain modulo D extend the first sign by that chain's known L-periodic twist. After L steps the twist sum may be nonzero, but after 2L steps it cancels in characteristic two. The resulting global sign template is 2LD-periodic. Good chains match everywhere, and errors occur only in the footprint, each chain containing at most ceil(M/D) ranks. Thus
\[
\operatorname{dist}(x,\text{the constructed sign template})
\le \lceil M/D\rceil |P-\operatorname{supp}R|
\le \lceil M/D\rceil W|P|.
\]
The number of potentially bad sites is proportional to the chain length M/D, not M/(LD); the latter would lose a factor L. In a direct finite check for D in {4,8,16,32} and alternating random twists of common phase-length 12, the full footprint inequality held in all 360 generated cases.

## Apply the spectral bound and let different periods share an lcm

Set H=2LD and fix a>1 close to 1. Use the inner sign window from rank ceil(N^u) to floor(H^a), which lies inside the band when \(L\le D^\tau\) and \(a(1+\tau)(v-\delta)<v\). Its discarded prefix is O(D), admissible in the suffix-robust sign theorem. The Hamming lower bound there is \(H^{a\beta-\eta}\) for any small eta>0. With M<=H^a, the footprint inequality gives
\[
|P| \gg D H^{a(\beta-1)-\eta}/W.
\]
Taking a-1, tau and eta small enough makes the last lower bound \(\gg D^{\beta-\epsilon}/W\), since beta is between 1/2 and 1. Finally set \(L=\operatorname{lcm}(1,\ldots,\lfloor c\log D\rfloor)\); the elementary Chebyshev estimate \(\log L=O(c\log D)\) makes \(L\le D^\tau\) by choosing c small enough. Any phase that has some period up to c log D is then good, completing the claim.

The argument is a composite of a phasewise lcm and a modular footprint, not an independence argument or a demand for all columns to share a shortest period. It uses no zero-location hypothesis. As with the mixed-phase theorem, the bands are fixed power ranges, not arbitrarily short moving collars.

## Finite-state generators and transient phases

The same lower bound counts phases that cannot be produced by any deterministic unary finite-state machine with at most K=floor(c log D) states. A unary machine is a single deterministic next-state map with a bit output; the machine, transition graph, output map and starting state may all vary by phase. A path through K states has transient length at most K and a cycle of length at most K. More generally allow each column an arbitrary transient of K readings followed by a period at most K. Start the inner sign interval at ceil(N^u)+(K+2)D, discarding all such transients. The discarded rank is O(D log D), still <=H^kappa for any fixed kappa between 1 and a for large D, and all other spectral and footprint estimates are unchanged. Thus at the same polynomially many output phases even a phase-specific generator of logarithmically many states cannot reproduce the column. As a special case one can replace the machine by an arbitrary affine binary shift-register recurrence of order <=floor(log_2 K), since its internal state space has at most K elements. This is a lower bound for unary phase generators, not automata with arbitrary external input or an exclusion of all short patterns.
