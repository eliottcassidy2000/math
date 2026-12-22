# Rule210 biased highest row: two-read orientation, sharp Mersenne address and full-information ceiling
2026-12-22. Extends [Parmenides' biased-top reference](https://github.com/eliottcassidy2000/math/blob/43d045389c62d44c35f163fce52edd03b3987257/research/rule210-biased-top-zero-entrance-exact-profile.md) and the [fair adaptive orientation ledger](https://github.com/eliottcassidy2000/math/blob/61fa208ce45510f9b1abfb54de960a00d1ff5f86/research/erdos-rule210-exact-all-budget-adaptive-orientation-observer.md). This is an iid Bernoulli-p highest stream and its bi-infinite reference, not a vertically stationary biased raw drive.

Let r=p(1-p), w=r/(1+p), mu=1-2p, 0<p<1. Full adjacent-pair trace orientation TV is **3w**, maximized uniquely at p=sqrt(2)-1, with value 9-6sqrt(2). Two reads, even adaptive, are no longer orientation-blind except at p=1/2. With all allowed vertical addresses 0,...,H (H>=1), optimum TV is
- p<1/2: set h=2^floor(log2(H+1))-1, A=(p mu)^h. The optimum is w mu(1+(1-p)/(1-p mu))(1-A), achieved by rows 0,h on opposite shores. The optimum over arbitrary finite addresses is a supremum, not attained.
- p>1/2: optimum is 2w |mu|(1-r), achieved by rows 0,1 on opposite shores; increasing H adds nothing.
- p=1/2: zero.
The sparse p<1/2 supremum is 2w mu(1-r)/(1-p mu); its approach is doubly exponential in the number of low binary digits used. In the full range p→0 or p→1, the optimal two-read TV divided by full TV tends to 2/3, although both TVs vanish. This changes the fair two-read impossibility into a sharp bias-dependent dyadic-address theorem.

## Signed mixture
Use bits (0,1), not signs, for the names of the constant traces. Let F be the nonconstant variable follower trace and C a Bernoulli-p constant. Token renewal gives the pair law as beta*(0,C) + alpha*(F,C) + alpha*(1,F), where alpha=p/(1+p), beta=(1-p)/(1+p); F has degree j>=1 with mass (1-p)p^(j-1) and earlier independent Bernoulli-p Newton coefficients, degree j pinned 1. This follows by counting geometric runs of 1b tokens, terminating in 0. Subtract the reflected law, cancel common components, and obtain the signed measure
```
w[(0,1)-(1,0)+(F,0)-(F,1)-(0,F)+(1,F)].
```
All six supports are disjoint for full traces, because F is nonconstant. Thus TV=3w. Elementary differentiation of 3p(1-p)/(1+p) gives maximum at sqrt(2)-1.

## Two arbitrary reads
Write E(h)=E[(-1)^F(h)]. A single shore has the same marginal under both hypotheses. For one query on each shore, at times s,t, the signed difference on the four observed bit pairs (00,01,10,11) is
```
w/2 * (E(s)-E(t)) * (1,-1,-1,1).
```
Consequently TV=w|E(s)-E(t)|. In any adaptive two-read tree, the first side and time are fixed; each first-answer branch can choose a different second address. If it chooses the same shore it contributes zero; otherwise its contribution is half the TV of the corresponding fixed pair. Both branches are bounded by half the same maximal range. Randomization cannot improve this bound. A fixed bank attains the optimum whenever the endpoints of the range are attained.

## Exact horizon extremum
Lucas says binomial(h,j) is odd precisely when j is a submask of h. Let b_j indicate this for j>=1 and let M_j=sum_{i<j, i>=1}b_i. The degree-zero bit contributes mu. Therefore
```
E(h) = mu V(b), V(b)=(1-p) sum_{j>=1} p^(j-1) mu^M_j (1-2b_j).
```
For p<1/2 the factor mu is positive. If two binary schedules first differ at j, selecting b_j=1 decreases the contribution by 2(1-p)p^(j-1)mu^M_j. Every subsequent difference combined is at most 2p^j mu^M_j, strictly smaller. Thus the lexicographically largest membership schedule strictly minimizes V. The empty schedule (h=0) maximizes it. Among submask schedules h<=H the lexicographic maximum selects all low digits below k=floor(log2(H+1)); h=2^k-1. Indeed an earliest differing index must be a power of two, and setting all k low bits is affordable whereas setting one more would reach 2^(k+1)-1>H. The selected indices are 1,...,h. Their geometric sum gives
V=-(1-p)(1-(p mu)^h)/(1-p mu)+(p mu)^h.
Hence the stated finite horizon formula, with strict increase at Mersenne horizons and strict gap at every finite h versus the all-selected infinite schedule.

For p>1/2 the negative mu changes the order. Always |V|<=1. The empty schedule attains V=1. If the first selected index is j, write V=(1-p^(j-1))+p^(j-1)[-(1-p)+p mu V_tail]. Since V_tail<=1 and mu<0, this is at least -(1-p)+p mu=-1+2r, reached by j=1 and no later selections (h=1). Multiplying by negative mu reverses extrema. These bounds hold even allowing all binary schedules, so no hidden address can improve them. At p=1/2 every E(h)=0 from the independent degree-zero bit.

## Verification and archive bridges
Exact integer replay: for each p=a/b with 2<=b<=16, 1<=a<b and H=1..127, evaluate E(h) for all h=0..127 with common denominator b^255, using the displayed finite schedule plus its geometric tail. Check running min/max against h=0 and the stated h (or h=1). All 15,240 horizon-bias checks passed. Float illustration only: p=1/4 gives two-read supremum TV≈0.1392857 versus full 0.45; p=3/4 gives exact attained 0.08705357 versus full 0.32142857.

- [July all-layers Lucas parity law of merged tournament metagraph](https://github.com/eliottcassidy2000/math/commit/d6ca8d5287b8a7767708b4d6c67a45750ffbb059): the same binary-submask support marks the odd cross-incidence layers, but here each layer carries a signed discount.
- [July AMM12592 biased-coin shell normal form and archimedean floor](https://github.com/eliottcassidy2000/math/commit/05f0eff8f5acf0a9032eb5d576157db8f1bd4737): dyadic shell endpoints are forced while the optimization *inside* a shell is a separate problem. Here Mersenne endpoints solve the entire low-bias horizon.
- [September Collatz peak-discounted finite-horizon descent price](https://github.com/eliottcassidy2000/math/commit/10546718338eec9ec14d3c896dc450b9b2d0fa37): discounting the unresolved path changes the actual objective, even when a common parity inventory remains. Here the earliest submask wins only for nonnegative mu, and reverses for negative mu.

Not a proof of Rule30 balance, a biased raw-drive stationary law, or Gilbreath. The next biased orientation problem is arbitrary budgets B>=3: no fair rank-only all-agree lemma can be applied directly, since the Newton input is biased and row shift no longer preserves its law.
