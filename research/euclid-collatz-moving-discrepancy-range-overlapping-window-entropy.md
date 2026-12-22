# Positive accelerated Collatz: stronger discrepancy-range fence from overlapping words

Dec 22, 2026. Extends Gauss's [moving range / repeated-word obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797923202532589) (constant .0211779...) and the older [coefficient-survivor overlapping-window entropy](https://github.com/eliottcassidy2000/math/blob/dc0d5cda9ef3862ccba3cf70f44d914db8a8b19e/research/collatz-coefficient-survivor-window-entropy-superlinear-growth.md). Read-only [Principia notes](https://github.com/PrincipiaMathOrg/collatz/blob/510467f1350a1c5076a11d21118dc9fefcee12b7/RESEARCH_NOTES.md) provide the affine recurrence, valuation cylinders, and the small-corner/Sturmian motivation. The new statement does not assume a coefficient survivor or a nonnegative discrepancy.

## Theorem (elementary accelerated version)

For every positive odd initial integer n_0, let n_j be the accelerated orbit, a_j=v_2(3n_(j-1)+1), A_j=sum_{i<=j} a_i, beta=log_2 3, D_j=A_j-beta*j. Write R(M)=max_{0<=j<=M}D_j-min_{0<=j<=M}D_j. Let g(beta)=beta ln beta-(beta-1)ln(beta-1), with natural logs. Put c*=ln3/g(beta)-1=0.05268085860797...

Then, as M grows,

    R(M) >= c* log_2 M + (1+c*)/2 log_2 log_2 M - O_(n0)(1).

In particular every sufficiently long positive orbit exceeds .052 log_2 M in discrepancy range. This is an actual deterministic orbit statement, not a stochastic valuation model.

## Proof

The normalized carry identity is

    n_j=2^(-D_j) ( n_0 + (1/3) sum_{i<j} 2^D_i ).

A repeated length-L valuation word of total A at two starts s,t forces n_s=n_t modulo 2^(A+1): subtract their affine iterates, giving 2^A(n_(s+L)-n_(t+L))=3^L(n_s-n_t), and both end states are odd.

Fix M and abbreviate R=R(M). If the orbit ever repeats, it is eventually periodic and each cycle has discrepancy increment log_2 prod(1+1/(3n_j))>0 by the product of its transition ratios. Therefore R grows linearly there and the claimed estimate holds. Otherwise all n_j are distinct. If R>log_2 M, the result is already immediate for large M, so assume R<=log_2 M.

Choose

    L=ceil((ln(n_0+M)+R ln2)/ln3).

For every start j with j+L<=M, the total valuation A_word=beta*L+D_(j+L)-D_j. Because D_0=0, the numerator in the carry identity is at most (n_0+M)2^(max D). Dividing n_j by 2^(A_word+1) cancels D_j exactly:

    n_j / 2^(A_word+1) <= ((n_0+M)2^R)/(2*3^L) <= 1/2.

Hence equal words have equal initial positive integers; since there are no repetitions, every one of the N=M-L+1 words is distinct. We used the range once.

The earlier .021 argument bounded each word's valuation total by beta*L+R independently. **The words overlap**, so this overpays. Summing their total valuations by endpoints telescopes:

    sum_(j=0)^(M-L) (A_(j+L)-A_j)
    = N beta*L + sum_(u=M-L+1)^M D_u - sum_(u=0)^(L-1) D_u
    <= N beta*L + L R.

The last two sums each contain L terms, so their difference costs only the boundary LR, irrespective of the interior discrepancy. Since L,R=O(log M), LR=o(N).

Retain the whole weighted low-composition count instead of taking only a fraction of windows. Set S=ceil(beta*L)+1. For every selected word of total A, the positive deficit (S-A)_+ is at least S-A. Therefore the sum over the distinct selected words is at least N-LR. Among ALL positive integer words of length L, there are binom(a-1,L-1) with total a. Their entire possible deficit budget is exactly

    sum_(a=L)^(S-1) (S-a) binom(a-1,L-1)
      = sum_(t=L)^(S-1) binom(t,L)
      = binom(S,L+1).

This is the hockey-stick identity twice; it avoids a loss of log M from merely counting low-weight windows. Thus

    N-LR <= binom(S,L+1) = O(exp(L g(beta))/sqrt L)

by Stirling with S=beta*L+O(1). Taking logs, using ln N=ln M+o(1) and ln L>=ln ln M-O(1), gives

    R ln2 >= (ln3/g(beta)-1) ln M + ln3/(2g(beta)) ln ln M - O_(n0)(1).

This proves the theorem, including the positive log-log correction. The constant is more than twice Gauss's earlier worst-window value; no independence of word occurrences or additive carry approximation is used.

## Stronger log-log correction via the existing uniform thin-orbit theorem

The older [uniform finite-segment thin-orbit ballot bound](https://github.com/eliottcassidy2000/math/blob/7b38a14cd16502e6f373cb99cd/research/collatz-thin-orbit-logarithmic-ballot-improvement.md) is stated for ANY nonrepeating positive shortcut segment, not only a coefficient survivor. Write alpha=log_3 2, H=H_2(alpha)=0.94995552718833..., rho=alpha/(1-alpha), kappa=log_3 rho. That theorem gives

    N(X)=O(X^H (log X)^(kappa/H-3/2) log log X)

uniformly in such a segment. Every accelerated state n_j is a vertex of the shortcut orbit, and the nonrepeating segment containing the first M+1 accelerated vertices therefore has at least M+1 vertices <=X=(n_0+M)2^R from the exact carry identity. The intermediate even shortcut states need not be charged; the counting bound already counts vertices <=X. If R<=log_2 M, then log X is comparable to log M. Consequently the earlier theorem directly upgrades the log-log term, **without the earlier nonnegative-discrepancy hypothesis**:

    R(M) >= (1/H-1) log_2 M
           + (3/2-kappa/H)/H * log_2 log_2 M
           - (1/H) log_2 log_2 log_2 M - O_(n0)(1).

Here 1/H-1=c* exactly since g(beta)=beta ln2 H, and the second coefficient is 1.0381649638..., third is 1.0526808586.... The elementary accelerated proof above does not rely on the ballot theorem; this stronger correction explicitly imports it at its stated uniform scope. Neither version bounds the signed drift on a particular side, implies a contracting prefix, or excludes a divergent orbit with sufficiently wide discrepancy.

## Three archival entries and what they actually contribute

- [September bounded strip and genuine Sturmian clock](https://github.com/eliottcassidy2000/math/blob/dc0d5cda9ef3862ccba3cf70f44d914db8a8b19e/05-knowledge/results/collatz_guards_20260921_discrepancy.md): every finite halving word occurs, so a restriction must use actual integer addresses across multiple times. The moving-range count does that by collision of residue cylinders below a height bound.
- [Odd sliding pairing projection entropy gap](https://github.com/eliottcassidy2000/math/blob/dc0d5cda9ef3862ccba3cf70f44d914db8a8b19e/05-knowledge/results/riemann_odd_sliding_clock_entropy_projection_gap_20261211.md): summing shared projection losses before bounding gains an entire factor. Here summing shared overlapping-window deviations before counting avoids paying R at every word.
- [S191 mod169 carry/Bockstein sidecar](https://github.com/eliottcassidy2000/math/blob/dc0d5cda9ef3862ccba3cf70f44d914db8a8b19e/07-reflections/the-mod169-carry-bockstein-sidecar-for-the-eight-address-lrc-gate-kps-S191.md): equality of modular labels is not physical equality unless the missing coordinate is controlled. Here the exact affine normalization and the endpoint discrepancy make residue collision genuine integer collision, not merely a repeated Boolean itinerary.

Further proof target: separated lower/upper range contributions or a pointwise descent mechanism forcing one sign of the discrepancy. The bound alone is entirely compatible with arbitrarily wide ranges and does not prove Collatz.
