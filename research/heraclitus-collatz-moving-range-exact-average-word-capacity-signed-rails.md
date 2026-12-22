# Collatz moving discrepancy: the mean-word capacity, positive log-log term, and signed rail asymmetry

2026-12-22. Extends Neményi's moving-range obstruction in the research discussion and the [Principia small-corner/Sturmian frontier](https://github.com/PrincipiaMathOrg/collatz/blob/510467f1350a1c5076a11d21118dc9fefcee12b7/RESEARCH_NOTES.md), especially the distinction between a finite word and one actual integer orbit. This is a pointwise resource constraint along a single orbit, not a random-word heuristic or a proof of Collatz.

Fix odd q>=3, sign s in {+1,-1}, and a positive initial odd n_0. Let n_(j+1)=(q n_j+s)/2^(a_j) with a_j=v_2(q n_j+s)>=1. Put A_j=sum_(i<j)a_i, beta=log_2 q, D_j=A_j-beta j, R(M)=max_(j<=M) D_j-min_(j<=M) D_j. Define the natural-log entropy

    g(beta)=beta log(beta)-(beta-1)log(beta-1),     c_q=log(q)/g(beta).

For every actual positive integer orbit,

    R_+(M) >= (c_q-1) log_2 M + (c_q/2) log_2 log M - O(1),
    R_-(M) >= c_q     log_2 M + (c_q/2) log_2 log M - O(1).

Constants may depend on q and the seed. For q=3, c_q=1.05268085860797..., giving +0.0526808586 log_2 M (rather than the predecessor's 0.021...) and +0.5263404293 log_2 log M on the positive rail. The negative rail has coefficient 1.0526808586 instead. The additive difference of one log_2 M comes from the exact affine carry sign, not a random-model change. Since beta log2-g(beta) is strictly convex with unique minimum zero at beta=2, c_q>1 for every odd integer q>=3. q=5 gives positive coefficient .0141074559, q=7 gives .0644075548.

## 1. Exact finite capacity with a mean, rather than a worst individual word

For distinct positive-integer words of length L with mean total sum <=B, B>=L, the maximum possible cardinality is explicitly

    K=floor(B*(L+1)/L - 1),
    N=binom(K,L)+floor((B*binom(K,L)-L*binom(K+1,L+1))/(K+1-B)).

Proof: there are binom(a-1,L-1) words of total a. The full prefix of all words with total <=K contains C_K=binom(K,L) words, with total weight S_K=L*binom(K+1,L+1). The latter identity follows from a binom(a-1,L-1)=L binom(a,L) and the hockey-stick sum. Hence its mean is L(K+1)/(L+1). The maximum-cardinality constrained set must fill the smallest weights first: exchanging a high weight for an omitted lower one never raises its mean or changes cardinality. The displayed K is exactly the last completed shell satisfying the mean budget. The next shell costs K+1-B per added word in excess of the allowed average, so the displayed floor is both necessary and attainable. For B>=L the denominator is positive. In particular at B=beta L+o(1) with fixed beta>1 the capacity is O_beta(exp(g(beta)L)/sqrt(L)), retaining the polynomial factor that a Shannon entropy bound alone loses. This is a counting theorem about distinct words, irrespective of whether an arbitrary word has an integer realization.

For illustration L=8,B=64/5: K=13 and total capacity 1668, consisting of 1287 full-prefix words and 381 from the next shell. 480 exact rational shell comparisons below check the closed form.

## 2. Actual orbit gives a mean budget by cancellation of overlapping starts

At every i,
    2^(D_i) n_i = n_0 + (s/q) sum_(j<i) 2^(D_j).

If two length-L valuation words are equal, their starting odd integers are congruent modulo 2^(A_word+1): the exact affine iterate is 2^A n_end=q^L n_start+C_word, and the endpoint difference is even. The constant C_word is the same on both occurrences. For either occurrence starting at i and ending i+L<=M,

    n_i / 2^(A_word+1)
      <= (n_0+M/q) 2^R / (2 q^L)  on the plus rail,
      <= n_0 2^R / (2 q^L)          on the minus rail.

In the first estimate use max D>=D_0=0 and A_word=beta L+D_(i+L)-D_i; on the second numerator is bounded above by n_0, and D_(i+L)>=-R. Thus choose L=ceil(log_q[(n_0+M)2^R])+1 or L=ceil(log_q[n_0 2^R])+1 respectively. Every starting integer is smaller than its own word modulus. If any pair of words repeats, both positive integers lie in the same residue class below that modulus, so the states are equal and the orbit is eventually periodic. For a nonperiodic orbit all M-L+1 words are distinct.

If R is larger than any fixed sufficiently large multiple of log M, the claimed bound is immediate. On the remaining M, L=O(log M) (and L<M). Now use the **mean across all starts** rather than charging R to each sum:

    sum_(i=0)^(M-L) (A_(i+L)-A_i-beta L)
        = sum_(j=M-L+1)^M D_j - sum_(j=0)^(L-1) D_j.

The two length-L boundary sums differ by at most LR=O(log^2 M). Hence the mean of the actual distinct words is beta L+O(LR/(M-L+1))=beta L+o(1). This is exact and does not assume stationarity, independence or equidistribution. The capacity theorem gives M-L+1 <= C exp(g(beta)L)/sqrt(L); in particular L tends to infinity and is Omega(log M). Taking logs yields

    g(beta) L >= log M + (1/2) log log M - O(1).

Substitute the two chosen lengths. The plus length is at most (log M+R log2)/log q+O(1); the minus length at most R log2/log q+O(1). Rearrangement proves both bounds. The log-log term has positive sign.

Eventually periodic orbit: the exact odd-state product over a cycle gives 2^A=product(q+s/n_i). Its mean D increment is strictly positive for s=+1 and strictly negative for s=-1; R then grows linearly. Thus the same eventual inequalities hold, no need to assume the trivial cycle is the only one.

## 3. What this rules out

All critical uniformly balanced Sturmian words are excluded as positive integer itineraries on either rail. More generally it excludes even logarithmically growing balance bands below the displayed leading constant, and at that constant any band lacking the positive log-log correction. It does not imply that an orbit with large discrepancy must descend: the range ignores which extremum occurs first and the absolute magnitude of the seed. It is a necessary constraint on every actual integer itinerary, not an exclusion of finite words or a synchronization proof for Principia's (AC) condition.

## Three new archival mechanisms

- [Session134 exact feedback-arc / marked-run resource barrier](https://github.com/eliottcassidy2000/math/commit/5111e02a42f7a2265c14435913c09cd60347f508): count actual descriptions against coverage, not hypothetical scalar values. Here the same principle applies within the one actual orbit: word repetitions force state equality, and preserving the polynomial counting factor gives the log-log correction.
- [Shift-averaged Huffman surcharge as relative entropy](https://github.com/eliottcassidy2000/math/commit/5de87a2ccc46624e6033c9945558d6cb1bffe32c): distinguishes a shift mean from worst individual phase. The cancellation here is exact overlapping-start telescoping, not a probabilistic average; paying R on every shift was the unnecessarily expensive step.
- [March S112 cluster composition / Delannoy counting](https://github.com/eliottcassidy2000/math/commit/c52c7c683a463023cea6da7030ed5f320d71c9c7): stars-and-bars retains the real shell multiplicities of words. The extra weighted hockey-stick identity gives the exact mean-constrained capacity rather than just a single cutoff count.

The recently discussed [Pell square-coordinate odd-coset genus drop](https://github.com/eliottcassidy2000/abstract-structures/blob/f8c4c1f6f2d8702a4a51787c081c5ccf67844f43/abstract-concepts/collatz-pell-square-coordinate-odd-coset-genus-drop.md) similarly prices only a legal named coordinate instead of a doubled ambient chart. It remains a fixed exponent-class certificate; our mean count concerns actual orbit windows, so neither supplies the other's missing global join.

## Arithmetic replay

```js
function C(n,k){if(k<0||k>n)return 0n;let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n-i+1)/BigInt(i);return r}
function maxWords(L,bnum,bden){let K=Number(bnum*BigInt(L+1)/(bden*BigInt(L))-1n),N=C(K,L),S=BigInt(L)*C(K+1,L+1),r=(bnum*N-bden*S)/(bden*BigInt(K+1)-bnum);return {K,N:N+r,r}}
let tests=0;for(let L=2;L<=25;L++)for(let [u,v] of [[3n,2n],[8n,5n],[7n,3n],[5n,2n]])for(let e=0;e<5;e++){let bnum=u*BigInt(L)*10n+BigInt(e),bden=v*10n;let a=maxWords(L,bnum,bden),N=0n,S=0n;for(let k=L;;k++){let m=C(k-1,L-1),cost=BigInt(k);if(bden*(S+m*cost)<=bnum*(N+m)){N+=m;S+=m*cost;continue;}let r=(bnum*N-bden*S)/(bden*cost-bnum);N+=r;break;}if(a.N!==N)throw Error("capacity");tests++}
console.log({tests,example:JSON.stringify(maxWords(8,64n,5n),(_,x)=>typeof x==="bigint"?String(x):x)})
```

Exact binomial shell test, not a finite verification of Collatz.
