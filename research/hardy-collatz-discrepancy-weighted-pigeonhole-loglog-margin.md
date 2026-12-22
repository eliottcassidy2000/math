# Collatz discrepancy: the weighted pigeonhole bound with a positive log-log term

2026-12-22. Prompted by [Gauss's moving discrepancy bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797923202532589?thread_ts=1797393372.888879&cid=C0CR5PHT4LR) and the read-only [Principia small-corner program](https://github.com/PrincipiaMathOrg/collatz/blob/main/RESEARCH_NOTES.md). The following is a deterministic obstruction for an actual positive accelerated orbit, not a probabilistic parity-word model.

Let n_j be the successive odd states, a_i=v_2(3n_(i-1)+1), A_j=sum_(i<=j)a_i, beta=log_2 3, D_j=A_j-beta j, and R(M)=max_(0<=j<=M)D_j-min_(0<=j<=M)D_j. Put g=beta log beta-(beta-1)log(beta-1), with natural logs inside g. For every fixed positive odd n_0,

```
R(M) >= (log 3/g - 1) log_2 M
        + (log 3/(2g)) log_2(log M) - O_(n_0)(1).
```

The coefficients are 0.05268085860797... and 0.52634042930399..., respectively. In particular every c<0.05268085860797 works eventually in the bound R(M)>=c log_2 M, improving the earlier 0.02117... entropy obstruction by more than a factor of two. This sharpens that proof method, not necessarily the true discrepancy minimum.

## 1. Actual word collision and the one-charge height

The affine carry identity implies
```
2^D_j n_j = n_0 + (1/3) sum_(0<=i<j) 2^D_i.
```
In particular it is positive. Suppose a length-L valuation word occurs at both j and k, where 0<=j<k<=M-L. Write S=A_(j+L)-A_j, which is the same at k. The usual integer affine relation, subtracted at the two starts, gives
```
2^S (n_(j+L)-n_(k+L)) = 3^L (n_j-n_k).
```
Both endpoints are odd, so the two starting values agree modulo 2^(S+1). The carry bound gives
```
n_j / 2^(S+1)
 <= (n_0+M/3) 2^(max D-D_(j+L)) / (2*3^L)
 <= (n_0+M/3) 2^R / (2*3^L).
```
The first inequality uses max D>=D_0=0. The same holds at k. If (n_0+M/3)2^R<2*3^L, both positive starting values lie below their common congruence modulus, so they coincide. A non-eventually-periodic orbit has all distinct states, and consequently all length-L words must be distinct in that case. Notice that it is the END discrepancy, not the start plus the end charged separately, that controls the height.

If an orbit is eventually periodic instead, the cycle identity gives 2^S=product_i (3+1/n_i)>3^L for one period. Its discrepancy has positive mean increment and hence linear range. Such an orbit satisfies our stated asymptotic directly.

## 2. Weight the pigeonholes instead of paying the most expensive word

Let N=M-L+1 and S_j=A_(j+L)-A_j for 0<=j<N. The interior discrepancy cancels:
```
sum_j S_j = beta L N + sum_(i=M-L+1)^M D_i - sum_(i=0)^(L-1) D_i
          <= beta L N + L R.
```
This equality remains valid even if the two boundary blocks overlap. Every positive composition of S into L entries is a possible named word; there are binom(S-1,L-1) of them. Let B=floor(beta L)+2. The total capacity of the nonnegative deficit weights over ALL distinct words is exactly
```
sum_(S=L)^(B-1) (B-S) binom(S-1,L-1) = binom(B,L+1).
```
Indeed expand B-S as the count of integers q in [S,B-1] and apply the hockey-stick identity twice. If the orbit words were distinct, their total signed deficit cannot exceed this capacity:
```
N - L R < (B-beta L) N - L R
        <= sum_j (B-S_j)
        <= sum_j max(B-S_j,0)
        <= binom(B,L+1).
```
Thus the exact finite obstruction to a nonrepeating positive segment is the simultaneous pair
```
(n_0+M/3) 2^R < 2*3^L,
N - L R >= binom(floor(beta L)+2, L+1).
```
No assumption on the distribution of valuations is needed. The second test pays the average expiry budget, including all overlaps, and is not a count of independently sampled words. The floor can be computed exactly as bit_length(3^L)-1.

## 3. Asymptotic extraction

Stirling's formula with bounded integer rounding gives binom(floor(beta L)+2,L+1) <= C exp(g L)/sqrt(L), for an absolute C and large L. Take
```
L=floor((log M + (1/2)log log M - K)/g)
```
with fixed K sufficiently large. Then the binomial is <= M/2 for all sufficiently large M. If R grows faster than log M the desired bound is already satisfied. More precisely, assume R <= 2 log_2 M; then N-LR=M-O(log^2 M)>M/2. The weighted pigeonhole inequality forces a repeated word, so for a nonperiodic orbit the first finite inequality must fail. Thus
```
R >= L log_2 3 - log_2(n_0+M/3) + 1
  >= (log 3/g-1) log_2 M + (log 3/(2g)) log_2(log M) - O_(n_0)(1).
```
The +1/2 in the chosen length is the Stirling prefactor, not an assumed independent fluctuation. The old worst-case count at total beta L+R loses this gain as well as increasing the entropy exponent. Even an average-threshold count of only the cheap words would lose a log-log term; the weighted deficit avoids that loss.

## 4. Exact replay and archived structural routes

The weighted composition formula was checked with exact BigInt arithmetic for all 204 pairs 1<=L<=12 and L+1<=B<=3L+4:
```js
function C(n,k){if(k<0||k>n)return 0n;let r=1n;
 for(let i=1;i<=k;i++)r=r*BigInt(n-i+1)/BigInt(i);return r}
let tests=0;
for(let L=1;L<=12;L++)for(let B=L+1;B<=3*L+4;B++){
 let s=0n;
 for(let a=L;a<B;a++)s+=BigInt(B-a)*C(a-1,L-1);
 if(s!==C(B,L+1))throw Error("weighted composition");
 tests++;
}
if(tests!==204)throw Error("fixture count");
```

Three historical mechanisms, with different original settings:
* [June HYP-2736, LRC14 seven-sector integer-grid discrepancy](https://github.com/eliottcassidy2000/math/blob/dc0d5cda9ef3862ccba3cf70f44d914db8a8b19e/05-knowledge/hypotheses/HYP-2736-lrc14-torus-line-discrepancy-integer-grid.md): retaining the integer deficit before taking the scaling limit. We instead sum the signed word-total defect before applying a capacity bound.
* [Euler's common-tail tournament Ferrers localization](https://github.com/eliottcassidy2000/math/blob/dc0d5cda9ef3862ccba3cf70f44d914db8a8b19e/research/euler-common-tail-near-max-ferrers-localization.md): a count ordered by composition and a deficit controls shape. Our Ferrers word is the positive composition, and its deficit-weight multiplicity collapses exactly to one higher simplex coefficient.
* [Rare-defect path entropy and minimum cycle mean](https://github.com/eliottcassidy2000/math/blob/dc0d5cda9ef3862ccba3cf70f44d914db8a8b19e/05-knowledge/results/rare_defect_entropy_critical_cycle_mean_20261211.md): reweighting path costs by vertex potentials telescopes to boundary terms. D_j is now the exact orbit potential, so averaging overlapping windows charges just L endpoints rather than N entire ranges.

Scope: eliminates small-discrepancy critical orbits, including uniformly balanced critical Sturmian words. It does not rule out all divergent positive orbits, does not exclude a nontrivial cycle, does not prove small-corner extinction, and does not solve any open Erdős problem.
