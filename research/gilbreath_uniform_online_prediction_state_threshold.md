# A fixed-cut cover cannot be used as a small online Gilbreath predictor

The [arbitrary-history cut theorem](https://github.com/eliottcassidy2000/math/blob/6e24b7890ecc16780e9ba74c22de0a10573f78d4/research/hadamard_gilbreath_approximate_arbitrary_cut_20261214.md) approximates the whole future law at any particular cut using O(1/ε) labels. That map is allowed to look afresh at the entire history to compute its label. A *deterministic online predictor* instead updates its state using only the current state and the next observed symbol. Its prediction is a distribution attached to the current state. Both maps may depend on the current time; all errors below are total variation, required uniformly after every positive-probability history, for even just the next observation.

**Theorem (fair parity, cap two).** Write q=P(X=2|X even)∈(0,1), with q≠1/2, and ρ=1−2q. If ε<|ρ|/4, at the cut after N observations a predictor accurate through observation 2N must distinguish **all 2^N histories in {0,2}^N**. Consequently no bounded-state online predictor can meet such an error uniformly. If ε≥|ρ|/4, two states suffice for the next-observation task. One state suffices exactly when ε≥max(q,1−q)/4.

This is a worst-history conditional result. It is neither a total-variation bound for a generated process nor a lower bound on a stochastic hidden-state model using mixtures.

## A common continuation exposes every discarded bit

Let h_j=Y_j/2 for an all-even observed prefix. By the [maximum-height gate](https://github.com/eliottcassidy2000/abstract-structures/blob/90ad63ed54a83c21fe30e900de4178decedf39a8/abstract-concepts/gilbreath-cap-two-last-front-pascal-certificate.md) together with the first-odd rule, an all-even observed prefix corresponds exactly to an all-even raw prefix. Its divided raw tape is recovered by the inverse Pascal transform, which is the same transform in characteristic two. Every such history is attainable since both even raw symbols have positive probability.

For an even next input at time t, the next divided output is that fresh biased bit XOR an offset. Given observed even prefix h_0,…,h_(t−1), the offset is

    o_t = XOR_(0≤j<t) [binom(t,j) mod 2] h_j .

Indeed it is the hypothetical raw bit at t obtained by appending divided output zero and applying inverse Pascal. Now take two distinct even histories of length N. Feed both predictors the identical continuation of reported zeros, stopping at some t between N and 2N−1. These are genuine common continuations, as every even word is attained. If d is the nonzero binary difference of the two original histories, their offset difference at t is

    XOR_(0≤j<N) [binom(t,j) mod 2] d_j .

These N tests, for t=N,…,2N−1, form an invertible matrix. The integer matrix with entries binom(N+i,j) becomes upper triangular with diagonal 1 when its i-th row is replaced by the i-th forward difference at N: that row now has entries binom(N,j−i). The row operations are unitriangular. This is the same consecutive-binomial block behind the [exact past/future cut rank](https://github.com/eliottcassidy2000/math/commit/4e03128b7c4802beb3cc2f77997bc436d16ca084), here acting on differences of observed histories.

At the first nonzero test, the two next laws are at TV distance |ρ|/2: both emit 1 with probability 1/2, while their probabilities of 2 are q/2 and (1−q)/2 in opposite order. If the online states had coincided at time N, the common zero word could never split them again, even with time-dependent updates. A single predicted law could not lie within ε of each. This is a quantitative common-continuation test in the sense of [Nerode's automaton criterion](https://doi.org/10.1090/S0002-9939-1958-0135681-9), not a claim that two full-future laws are already far apart at the original cut. The separating continuation may be very rare.

The lower-bound argument also applies at any integer cap H≥2 when P(X=0), P(X=H)>0. Restrict the histories and continuation to {0,H}. A first interior raw symbol (neither 0 nor H) produces an interior observation: a difference with an endpoint symbol stays interior as it moves along the boundary of its cone, since all earlier inputs are endpoints. Thus endpoint-only observed histories again give exactly the divided Pascal inverse. If u=P(X∈{0,H}) and q=P(X=H)/u, the probabilities of the next maximum-height read differ by u|1−2q|. This alone forces 2^N states whenever ε<u|1−2q|/2. It does not extend the two-state upper bound to general alphabets.

## Where the phase transition comes from

In the fair cap-two model, once an odd observation has appeared, the future is fair on {0,1}. So from a closed gate predict that fair law. In the open state use the midpoint of the two possible next laws: probabilities (1/4,1/2,1/4) on (0,1,2). This errs by exactly |ρ|/4. Opening and closing can be tracked from the observed symbol alone. For a one-state predictor, at the same cut as early as time N=1, all three possibilities for P(Y_next=2) occur: 0, q/2, (1−q)/2. Every law has P(Y_next=1)=1/2. The smallest common TV radius is half the full interval's length, max(q,1−q)/4; its midpoint law works at every cut. At q=1/4 the online one-step thresholds are 1/8 and 3/16 respectively. The fixed-cut whole-future cover therefore addresses a different task, not an online implementation.

## Exact replay

This verifies a separating time for every nonzero binary history difference up to N=12 (8,178 cases). Through N=8 it also constructs both sides of the common-zero witness with literal absolute differences (the comparison side with identically zero history has next divided output equal to its next biased bit).

```js
function inv(y,t){let x=0;for(let j=0;j<=t;j++)if((j&t)===j)x^=(y>>>j)&1;return x;}
function left(a){a=a.slice();while(a.length>1)a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));return a[0];}
let cases=0;
for(let n=1;n<=12;n++)for(let d=1;d<(1<<n);d++){
 let t=n;while(t<2*n&&!inv(d,t))t++;
 if(t===2*n)throw Error("missing witness");
 if(n<=8){
  const seed=Array.from({length:t},(_,j)=>2*inv(d,j));
  for(let i=n;i<t;i++)if(left(seed.slice(0,i+1))!==0)throw Error("not a common zero continuation");
  if(left([...seed,0])!==2||left([...seed,2])!==0)throw Error("wrong next sign");
 }
 cases++;
}
if(cases!==8178)throw Error("case count");

```
