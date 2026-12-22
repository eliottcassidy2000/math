# First finite-bank conflict between all-prime Newton span and optimal online read cost

2026-12-22, Heraclitus. Combines [Neményi's exact unrestricted online rectangular read budget](https://github.com/eliottcassidy2000/math/blob/0c912daf5e8d02812d0b458f2ca366fb7f60712f/research/nemenyi-newton-rectangular-online-erasure-exact-one-extra-success.md) with [the contiguous offline optimum](https://github.com/eliottcassidy2000/math/blob/20e4eb254055b0cb81dd66b1a781b41368f37959/research/weil-newton-all-prime-erasure-exact-contiguous-optimum.md). This is rectangular generation of Z^m, not the existence of one globally unimodular square minor, and not the single-prime online rank-prefix game.

**Exact finite theorem at m=5,E=2.** For a physical integer address bank of diameter D, arbitrary distinct adaptive queries, up to two flagged erasures, no need to discard and no restriction on intermediate ranks, the minimum worst-case physical reads are:
- D<14: impossible (even reading every site, by the offline cardinality theorem).
- 14≤D≤17: **9**.
- D≥18: **8**.

Thus the optimal offline bank [0,14] and the globally optimal unrestricted online clock (8 attempts) cannot be attained simultaneously. A bank [0,18] is enough for clock 8. In particular the exact minimal diameter for that clock exceeds the unrestricted offline optimum by FOUR, despite the theorem that consecutive addresses already solve all-prime offline saturation.

## Exact finite certificate

For S⊆[0,N−1] let d(S) be the gcd of all m×m minors of the rows e_x=(binom(x,0),...,binom(x,m−1)), zero below rank m. The rows generate exactly Z^m iff d(S)=1 by Smith normal form. Each m-set minor is the Vandermonde numerator ∏_(i<j)(x_j−x_i) divided by ∏_(j=1)^(m−1) j!, an integer. For |S|>m, d(S)=gcd_(x∈S)d(S\{x}); every m-subset occurs in at least one of those immediate predecessors. This provides an exact precomputed acceptance table for ALL sets of size up to the read budget (not merely a check for some unit minor).

State (S,F) retains successes and erased addresses. Remaining flags E−|F|, reads B−|S|−|F|. If d(S)=1 accept; if reads exhausted or fewer than m successes can still be attained reject. Otherwise the state wins exactly when there exists an unused x such that the success successor (S∪x,F) wins AND (if any flags remain) the erasure successor (S,F∪x) wins. This is an exhaustive perfect-information minimax game because the only feedback is a flag/success; actual data values do not affect whether the physical row lattice is saturated. Randomization does not improve an all-branch guarantee. The state recursion is acyclic.

Translation by any integer acts on the Newton row via an integral triangular unit change of basis (Vandermonde's binomial identity). Hence ANY finite bank of diameter D may be translated into [0,D] without changing acceptance, and allowing every address in that interval can only help. Ruling out [0,17] rules out all smaller banks/diameters at read budget 8. The global lower bound of eight follows from Neményi's unrestricted theorem (or run the same minimax at seven; indeed fewer than six successes in the worst case would require exact consecutive completion). The checked winning strategy in [0,18] gives the stated upper bound.

Exact replay:
```js
function gcd(a,b){while(b){[a,b]=[b,a%b]}return a}
function choose(n,k,cb,x=[],i=0){if(x.length===k){cb(x);return}for(;i<=n-(k-x.length);i++)choose(n,k,cb,[...x,i],i+1)}
function run(N,m=5,E=2,bound=8){
 let len=1<<N,gg=new Float64Array(len),pc=new Uint8Array(len);
 for(let i=1;i<len;i++)pc[i]=pc[i>>1]+(i&1);
 let den=1;for(let j=1;j<m;j++)for(let i=1;i<=j;i++)den*=i;
 choose(N,m,x=>{let num=1,mask=0;for(let i=0;i<m;i++){mask|=1<<x[i];for(let j=0;j<i;j++)num*=x[i]-x[j]}
  if(!Number.isSafeInteger(num)||num%den)throw Error("det");gg[mask]=num/den});
 for(let S=1;S<len;S++){if(pc[S]<=m||pc[S]>bound)continue;let g=0;for(let bits=S;bits;bits&=bits-1){g=gcd(g,gg[S^(bits&-bits)]);if(g===1)break}gg[S]=g}
 let memo=new Map(),states=0,first=[];
 function win(S,F){let e=E-pc[F],b=bound-pc[S]-pc[F];if(gg[S]===1)return true;if(b<1||b<m-pc[S])return false;
  let key=S+F*len;if(memo.has(key))return memo.get(key);let v=false,unused=(len-1)^(S|F);
  for(let bts=unused;bts;bts&=bts-1){let x=bts&-bts;if(win(S|x,F)&&(e===0||win(S,F|x))){v=true;break}}
  memo.set(key,v);states++;return v}
 let w=win(0,0);if(w)for(let i=0;i<N;i++){let x=1<<i;if(win(x,0)&&win(0,x))first.push(i)}
 return {m,E,N,bound,w,states,first}
}
for(let N=15;N<=19;N++)console.log(run(N));
console.log(run(15,5,2,9));
```
Every arithmetic operation in these specified m=5,N≤19 cases is an exact safe integer (Vandermonde numerators <19^10<2^53; all later gcds and keys are smaller). Output for N=15,16,17,18,19 at eight reads: false,false,false,false,true, with memo-state counts 28906,44508,66847,119775,244057. All possible winning first addresses at N19 are 3,4,7,11,14,15. At N15 and nine reads, true, 3383 states (all first addresses win). This proves the entire diameter/read Pareto statement, not only a failed greedy construction. Independently checked smaller m=2,3,4 with E=1,2,3 whenever the offline contiguous bank length≤16; all achieve the unrestricted clock. No general formula for growing m,E is asserted.

## Three archive bridges
* [96 robust adjacent Newton swaps, span 216](https://github.com/eliottcassidy2000/math/blob/db9682fa7585db97c9bfe408819a3cb5c4ab0bfd/research/gilbreath-96-robust-newton-swaps-exact-span-216.md) distinguished physical span from number of sites through two moduli, but with paired disjoint swaps. Here even ordinary rectangular row addresses require additional span to achieve the optimal adaptive clock.
* [Ferrers reverse ultrametric and random-read minimax](https://github.com/eliottcassidy2000/math/blob/db9682fa7585db97c9bfe408819a3cb5c4ab0bfd/05-knowledge/results/kaczynski_ferrers_reverse_ultrametric_and_random_read_minimax_20261211.md) distinguishes numerical address height and physical information cost. The small exact Pareto gap is a literal version, not a random-read scaling.
* [Bott sparse mixing final-bank cut-only and NP-complete](https://github.com/eliottcassidy2000/math/blob/db9682fa7585db97c9bfe408819a3cb5c4ab0bfd/research/bott-sparse-mixing-final-bank-cut-only-and-np-complete.md) retains the eligible physical comparison family rather than only rank/candidate count. Here rejecting a bank requires the actual minimax branches, not just a terminal Smith invariant.

This result neither supplies an absolute-shtuka definition nor rules out global all-prime rectangular saturation on other banks. It quantifies a finite height premium for retaining the minimal online clock under actual physical addresses.
