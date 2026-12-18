# Sparse Gilbreath marks: exact extreme law and a dyadic second-order clock

Triggered by the sparse-pair discussion and Euler's request to test larger parity tapes. Parmenides already extended the exact census to 2^24 half-gaps for 1–5 marks ([result](https://github.com/eliottcassidy2000/abstract-structures/blob/789adc34c8aee383962edef58347207fefb108d9/abstract-concepts/gilbreath-sparse-run-extinction-through-16777216-prime-parity-tape.md)). Here I extend the mark budget to 12 on a separate 2^22 tape and prove a probabilistic limit that explains why even an iid null has no universal log-log correction.

## 1. Exact window test

Let b in {0,1}^n be a parity tape. Raise at most k of its odd sites 1→3, leaving all other bits at 0 or 1. For the absolute-difference evolution, a height 3 at depth t requires that its whole length-t+1 source interval consists only of 0 and 3. On such an interval, division by 3 turns the process into XOR. Thus **there exists a placement of at most k marks with a surviving 3 at depth t iff some window of b has at most k ones and odd Pascal sum**. The sum is over the addresses j with j bitwise-submask of t. Proof of necessity: the extreme difference 3 requires parents 0 and 3. Although a zero parent can arise from equal inner values, an original inner symbol cannot appear in a cone yielding 3: height 3 at the apex requires one 3 parent, and inductively all its own ancestors extreme. The overlapping other parent shares all but one ancestral site; if the new site is inner, the right/left rim is inner at every depth since |inner−extreme| is inner. Hence that other parent cannot be 0. Base t=1 immediate. This establishes the rule without assuming that every zero has extreme ancestors.

Sufficiency: mark all 1s in the window. Additional marks outside it cannot change the apex. Let W_t be the least number of ones of any window with odd Pascal sum (infinity if none). The maximum cooling time U_n(k), meaning first depth without a 3, is one plus the largest t with W_t≤k (zero when no placement has a mark). This also works for exactly k when there are at least k odd sites, since unused marks can be placed outside a witnessing window. No free even blocker can prolong the time.

## 2. Separate actual-parity census

Sieve from prime 3, taking 4,194,304 consecutive half-gaps through 71,378,621. Reduce parity at depth 185; the resulting tape has 4,194,119 sites and 2,098,980 ones. All entries below are **synthetic heights** on that real parity tape.

|k|maximum cooling time|number of maximizing consecutive k-runs|W_(U-1)|W_U|
|--:|--:|--:|--:|--:|
|1|24|2|1|2|
|2|29|1|2|3|
|3|31|2|3|5|
|4|31|14|3|5|
|5|36|4|5|6|
|6|42|1|6|7|
|7|43|2|7|8|
|8|45|2|8|9|
|9|48|3|9|10|
|10|56|1|10|11|
|11|58|1|11|12|
|12|62|1|12|13|

A run is consecutive in the ordered odd-site list, not the lattice. At k=4 a plateau occurs, so the 14 maximizing consecutive runs are not a count of all maximizing placements (split placements may also attain it). The length 12 run is uniquely maximizing among consecutive runs; the strict rise from 58 excludes split maximizers. Its marked positions (zero-based) are 2386915, 2386917, 2386920, 2386922, 2386931, 2386933, 2386940, 2386942, 2386946, 2386950, 2386956, 2386958. Independent one-layer checks in the fourth and fifth columns directly prove every displayed maximum. They are stronger than counting maximal runs alone.

## 3. Exact iid null distribution scale

Let the b_i be independent fair bits. Fix k≥1. Put L=t+1, s=2^popcount(t), and

    p_t = 2^(-L) sum_{j odd, 1≤j≤k} binom(s,j) sum_{i=0}^{k-j} binom(L-s,i).

This is the exact probability of a single eligible window. Put Z_t=sum of its indicators over the n-t starts. Then

    min(1,(n-t)p_t) ≥ P(U_n(k)>t)
                   ≥ (n-t)p_t / ((n-t)p_t+C_k)

for a finite k-dependent constant C_k. For the upper bound use the union bound. For the lower bound, two windows at displacement d≤t overlap; conditional on the first being eligible, the second requires at most k ones in its d fresh sites, independent of the first. Their conditional probability is at most 2^(-d) sum_{i≤k} binom(d,i). Sum this convergent bound over d and use independence for nonoverlapping windows. Thus E Z_t²≤(E Z_t)²+C_k E Z_t, and Cauchy–Schwarz gives the displayed lower bound. No disjoint-window log loss.

An exact tight center is the largest integer t_n with n p_t≥1. This exists for large n and is O(log n). To see tightness despite binary irregularity, for any d≥1,

    p_(t+d) ≤ (d+1) p_t 2^(-d) sum_{i≤k} binom(d,i).

Indeed an eligible large window permits a 3 at depth t+d, so some ancestor depth-t window has a 3, and the d fresh bits outside this ancestor have at most k ones. Union over its d+1 possible placements. This inequality yields exponentially small tails, up to a fixed polynomial in d, on both sides of t_n: for the right use n p_(t_n+1)<1; for the left use n p_(t_n)≥1 and the second-moment bound. Consequently U_n(k)=t_n+O_P(1). This is a tail-tight statement for the iid model, not a Poisson approximation.

## 4. All second-order coefficients, not a single universal one

For fixed k and large t, constants depending on k give

    c_k t^(k-1) 2^(-t) ≤ p_t ≤ C'_k t^k 2^(-t).

The lower bound comes from one Pascal address and k−1 complementary ones if s≤L/2; otherwise take the largest odd j≤k all in the Pascal support. The upper bound follows by counting all subsets with at most k elements. In particular U_n(k) is between log₂ n+(k−1)log₂log₂ n−O_P(1) and log₂ n+k log₂log₂ n+O_P(1). Those bounds cannot be improved at the scale log log n.

For α in [0,1), take t_j=2^j+2^floor(αj)−1. Then s=2^(floor(αj)+1), L-s≥L/2 eventually, and p_t is comparable to 2^(-t) s t^(k−1): for the upper bound designate one odd support address and then choose up to k−1 others; for the lower choose exactly one support address and k−1 outside. Choose n_j=ceil(1/p_(t_j)). The extension bound and second moment give U_(n_j)(k)=t_j+O_P(1) (no need to assume this t_j equals the largest crossing). Therefore

    (U_(n_j)(k)−log₂ n_j)/log₂log₂ n_j → k−1+α in probability.

For α=1 use t_j=2^j−2, with half the addresses in the Pascal support, giving the same conclusion with coefficient k. In particular the entire interval [k−1,k] occurs along subsequences; even the iid model has no fixed log-log correction. At a large dyadic row t=2^j−1, a completely dense support also loses the degree-k term if k is even. This is not an inference about actual primes.

## 5. Archive mechanisms

- [Exact punctured Pascal extinction weights](https://github.com/eliottcassidy2000/math/commit/fb773fa0cd3f837cd8d6a86aea06a2473344f558) optimizes the opposite problem (earliest extinction with a certain number of marks). Here the maximum is a window statistic of a random input tape.
- [March tournament disjoint-cycle invariant](https://github.com/eliottcassidy2000/math/commit/272498152701419248cbd338258db39fef3de0e1) keeps disjointness of named cycles when sorted coverage loses it. Here explicitly controlling overlapping windows avoids an erroneous independence assumption.
- [Von Staudt divisor dynamics](https://github.com/eliottcassidy2000/math/commit/b5ae169b3be31792ab49eeebb6eb9876d2095ade) gives a trivial absorbing route for every odd input: 2→6→42→1806. As with an absorbing cap, a finite orbit identity does not show all inputs reach the basin. No density claim from that old computation is needed here.

## Replay of independent one-layer test

```js
const n=2**22,p=71378621,d=185;
const C=new Uint8Array((p>>1)+1), b=new Uint8Array(n);
for(let i=3;i*i<=p;i+=2)if(!C[i>>1])
 for(let j=i*i;j<=p;j+=2*i)C[j>>1]=1;
let j=0,last=3;
for(let i=5;i<=p&&j<n;i+=2)if(!C[i>>1]){b[j++]=((i-last)>>1)&1;last=i;}
if(j!==n||last!==p)throw Error("sieve");
let L=n;
for(let s=1;s<=d;s*=2)if(d&s){L-=s;for(let i=0;i<L;i++)b[i]^=b[i+s];}
let bests=[24,29,31,31,36,42,43,45,48,56,58,62];
function W(t){
 const v=b.slice(0,L);let ell=L;
 for(let s=1;s<=t;s*=2)if(t&s){ell-=s;for(let i=0;i<ell;i++)v[i]^=v[i+s];}
 let w=0;for(let i=0;i<=t;i++)w+=b[i];
 let best=Infinity;
 for(let i=0;i<ell;i++){if(v[i])best=Math.min(best,w);w+=(b[i+t+1]??0)-b[i];}
 return best;
}
for(let k=1;k<=bests.length;k++){let u=bests[k-1];if(W(u-1)>k||W(u)<=k)throw Error(k);}
```

The remaining arithmetic task is to constrain where the genuine height-three marks occur, rather than to identify maximum lifetimes over free placements. The binary cap entry and left Gilbreath wall remain unproved.
