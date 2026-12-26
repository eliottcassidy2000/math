# Exact polynomial tail order of the premature Collatz core clock

2026-12-26. For the limiting signed delay D=tau_core−tau_height on the moving ordinary Collatz 110 rail, constructed in [the microscopic limit and its independent Gaussian comparison](https://github.com/eliottcassidy2000/math/commit/4f0215db57a3678725eb70e9c4255f4051b8f562), the left tail has matching polynomial upper and lower bounds, not just a logarithmic decay rate.

Put b=log 2, a=log 3, p*=b/a, theta*=log(p*/(1−p*))/a, I=KL(p* || 1/2). Numerically p*=0.63092975357, theta*=0.48807713209, I=0.034688185232. Natural logarithms are used.

**Theorem.** There are constants 0<c<C<infinity such that for every sufficiently large integer t,
```
c t^(-3/2) exp(−I t) <= Pr(D<=−t) <= C t^(-3/2) exp(−I t).
```
The right tail already satisfies Pr(D=t+1)=Pr(D=t)/2 for t>=6. This theorem establishes the precise polynomial *order* on the left. It does not assert a limiting prefactor or exclude a lattice-phase modulation in that prefactor.

## 1. Killed-walk estimates at the zero-drift tilt

Under the tilted iid Bernoulli law p*, each shortcut increment is Z=a xi−b, of mean zero, bounded absolute size and positive variance. Let W_N be their sum. First, for a centered bounded-step walk started at x>=0, the probability of staying nonnegative through N steps is O((x+1)/sqrt N), also for the walk with negated increments. Here is a self-contained bound. If x>=sqrt N the assertion is trivial. Otherwise stop at exit from [0,L) with L=sqrt N. With bounded step magnitude M, optional stopping of the position gives probability of exiting at the upper boundary <=(x+M)/L. Exit time has finite expectation (a long run of increments of one sign exits, and disjoint such blocks give a geometric bound); optional stopping of position squared minus variance times time gives expected exit time <=C(x+1)(L+1) using the preceding upper-exit probability and bounded overshoots. Survival up to N is bounded by upper exit before lower exit plus probability of exit time>N, giving the desired order.

For all x>=0 and all k>=0 integer, the local killed-walk bound is now
```
P_*[x+W_j>=0 (0<=j<=N), x+W_N in [k,k+1)]
 <= C(x+1)(k+2) N^(-3/2).
```
Split N into three blocks of approximately equal lengths. In the first block require survival from x. In the last block read the increments in reverse with negative sign: survival from any actual endpoint in [k,k+1) implies survival from the higher endpoint k+1, so this condition depends only on the last-block increments. For fixed first and last blocks, the independent middle displacement must land in an interval of width one. Since each displacement of length L is a shifted a-spaced binomial lattice, at most a fixed number of its values belong to that interval and its maximal atom is O(L^-1/2) by the elementary binomial bound. Multiply the two survival bounds and the middle concentration bound. This use of shifted lattices does not assume a continuous fixed-time increment law.

A complementary lower bound for survival and a bounded nonnegative endpoint is equally elementary. Condition on exactly ceil(N p*) odd increments: W_N is in [0,a), that binomial count has probability >=c N^-1/2 by Stirling, and at least one cyclic rotation of any such word has all partial sums nonnegative (start after a minimum of the original partial sums; nonnegative total allows the wrapped part). Conditional on the count the words are exchangeable under cyclic rotations, so at least a fraction 1/N survive. Therefore
```
P_*[W_j>=0 for all j<=N, W_N in [0,a)) >= c N^(-3/2).
```
This lower bound does not require a general ballot asymptotic.

The likelihood ratio for N fair bits relative to the tilted bits is exp(−I N−theta* W_N). In particular the local upper bound summed against exp(−theta* final_height) gains N^-3/2, and the bounded-endpoint lower bound incurs only a constant further factor.

## 2. Summing over every possible premature core hit

Work first at any finite comparison starting height H0 above zero, with independent fair bits; let the initial height tend to infinity for D. A premature core hit at relative height H>=0 requires at least
```
m(H)=floor(H/b+2)+1
```
successive upcoming odd inputs. Exact equality can be ignored in the limiting continuous overshoot law; a one-bit adjustment in this lower bound on run length has no effect on any constants below.

For a delay of at least t after that candidate hit, set N=t−1 so physical survival must hold through the next N bits. For m(H)<=N/2, tilt these N bits all at once. The required first m are odd, of tilted probability p*^m; after them the height is x=H+(a−b)m>=0. The remaining length N−m is >=N/2. The local killed-walk upper bound, summed over final unit strips with weight exp(−theta* final_height), yields
```
P_fair(required odd prefix and physical survival)
 <= C N^(-3/2) exp(−I N) exp(theta* H) p*^m (H+m+1).
```
The likelihood-ratio identity W_N=final_height−H is why the exponential weight depends only on H and the final strip. Since theta*+log(p*)/b<0 (numerically −0.17637157536; the sign also follows from 0.6309<p*<0.6310, theta*<0.489 and log(p*)/b<−0.66), the remaining H weight is bounded by C(H+1)exp(−eta H) for some eta>0.

At each future candidate site, the height is known from past bits. The preceding [uniform strip occupation estimate](https://github.com/eliottcassidy2000/math/commit/f0c5331b89913b3ffce489129a32001b1d03ee48), scaled to natural logarithms, bounds expected visits to every unit-height strip by an absolute constant, uniformly in starting height. Thus summing over **all candidate sites and height strips**, not assuming independence of successive candidates, leaves the bound C t^-3/2 exp(−It). For m(H)>N/2 use only the original fair odd-run probability 2^-m; the same strip occupation bound and geometric sum give O(2^(-N/2)), negligible relative to the claimed order. This proves the desired upper bound uniformly for the high-start comparison family and hence for its limiting microscopic law.

## 3. A matching lower bound with a literal premature mark

Choose a large fixed preterminal height k so the probability of any earlier core hit is small by the exponential strip bound. On crossing below k, with positive probability no core event has occurred. The height lies in [k−b,k), and an all-even sequence of at most ceil(k/b) bits can then lead to the strip H in (0,b) without any core event (even inputs have no odd-core gate). In the limiting excess law the endpoint equalities have zero probability. The conditional probability of the all-even sequence is bounded below by a positive constant depending only on the fixed k.

From H in that strip, prescribe exactly r=3 odd inputs then one even input (fair probability 1/16). The core gate is satisfied at the first input since H<b, while all four physical states before and after that block remain above the height wall, because 3 log(3/2)−log2>0. Thus a genuine first premature core event has occurred. Fresh future bits are independent of the marked past. On the following N=t fair bits impose the cyclic-rotation lower event from section 1: nonnegative relative partial sums with endpoint in [0,a). It is sufficient for continued physical survival from the new positive height. The likelihood ratio on these words is at least exp(−It−theta* a), and their tilted probability is >=c t^-3/2. Multiplying the fixed positive marked-prefix probability gives the desired lower bound. The chosen prefix event stays uniformly positive as H0->infinity by the fixed-cutoff renewal excess construction; convergence of the integer signed-delay law passes these probabilities to D.

## Scope and archive distinctions

The proof uses fair finite-word comparisons and the already established limit law, not independence in an individual fixed integer orbit. It gives two-sided order, not the exact limiting constant. A fixed-time sum of the two irrational-ratio increments still lies on a shifted logarithmic lattice, so establishing a single prefactor rather than bounded phase modulation needs more than an ordinary nonlattice ladder-excess statement.

- [Microscopic delay and geometric right tail](https://github.com/eliottcassidy2000/math/commit/4f0215db57a3678725eb70e9c4255f4051b8f562) and [tight physical clock](https://github.com/eliottcassidy2000/math/commit/f0c5331b89913b3ffce489129a32001b1d03ee48): the marked premature run and true height survival are two separate events.
- [Earlier joint renewal-reward CLT](https://github.com/eliottcassidy2000/math/commit/5aa19a8461c399a569632c7ec25e83d14bcf9f2b): the same positive source prefix supplies the independent comparison blocks, not actual-orbit iid behavior.
- [First-termination ledger](https://github.com/eliottcassidy2000/math/commit/6f078dca77fb7e012b245b808b124f9daf7b419e) and [atomic tail reset](https://github.com/eliottcassidy2000/math/blob/9b4e1d914b0c90a34822b44105ba7215e0e34c90/05-knowledge/results/atomic_tail_reset_20261029/ATOMIC.md): the killed first passage requires both endpoint and surviving path, not a scalar rate alone. Three-block conditioning and cyclic rotations give exactly the missing polynomial order.

Ordinary Collatz, pointwise fixed-core firing, and the limiting left-tail prefactor remain open here.
