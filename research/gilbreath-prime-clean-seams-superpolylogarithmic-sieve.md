# Actual prime seams are rarer than every reciprocal power of log X

Let q_k be the k-th odd prime (q_0=3) and put a_i=(q_(i+1)−q_i)/2. A seam at q_k is **clean** if every orange support [i,j) (height at least 2 in the adjacent absolute-difference array) avoids straddling the seam: there is no such interval with i<k<j. In a cell-disjoint full-input tile cover, any cut between two consecutive tiles is clean. No assumption that a wedge stays binary or that infinitely many seams exist is made.

Write L=log X, ell=log L, and c=1/(2 log 2), with natural logs. Then for the actual consecutive primes
```
#{ clean seams q_k in [X,2X] }
     <= X exp(−c ell² + O(ell log ell)).
```
This holds already for a necessary finite test using only m=floor(ell/log 2) gaps on each side. For every fixed epsilon>0 almost every top prime in that interval lies in an orange-overlap component spanning at least exp((c−epsilon)ell²) gap sites (for a meaningful bound take epsilon<c). These are lower bounds on forced component sizes, not proofs of an infinite component or of orange at an illegal apex.

## Two near-affine prime strings are forced at a clean seam

In the crossing lattice the two extremal rays are [k−1,b) and [a,k+1). Each step compares the previous crossing height p with the pure-side cone h. By the [seam criterion](https://github.com/eliottcassidy2000/math/blob/a1ce812017daab86f30bcfd4503938fb5c16451b/research/gilbreath-disjoint-staircase-seams-and-knight-boundary.md) it is safe exactly when h≤1+p with p binary. Thus a clean seam has |a_k−a_(k−1)|≤1, and both one-sided prefix cones at every positive depth have values at most 2. This uses actual heights, not congruence colors. [Shannon independently obtained the four-color seam rule](https://github.com/eliottcassidy2000/abstract-structures/commit/7d6c33473502dbf2b80e4e973dfd87e1ea61323e); the two finite tests used here weaken it to the common cap 2.

Take a one-sided word v oriented outward. If its left-edge values at depths≥1 are at most 2, then every available cell at column i and depth≥1 is at most 2^(i+1): induct on i using A(t,i+1)≤A(t,i)+A(t+1,i). So |v_i−v_0|≤sum_(j<i)2^(j+1)=2(2^i−1). In particular both prime strings are determined by one common gap parameter h=a_k, the relative seed offset in {−1,0,1}, and two lists of integer errors with this explicit bound. This is a **bounded-error affine** condition at a growing number of positions, not a probabilistic independence assertion. For h≤B there are at most
```
3B · product_(i=1)^(m−1) (4(2^i−1)+1)^2
    = B exp((log 2)m² + O(m))
```
options for a tuple of 2m+1 distinct prime offsets around q_k. The largest offset is O(m(B+2^m)). The same bound can be recovered by curried inverse folds at each choice; the useful point for the sieve is the two coupled strings and their **single** large parameter.

## The uniform prime tuple bound

Take B=floor(exp(c ell²)), H a bound on offset magnitude as above, and s=2m+1. Summing the large right gaps over starting primes in [X,2X] telescopes and is O(X), by Bertrand's postulate for the last successor. Hence seams with h>B contribute O(X/B). The finite absence of m sites on the left is irrelevant for large X.

For completeness, fix any of the s distinct offsets in [−H,H]. Let nu(p) be the number of distinct forbidden classes at a small prime p, and keep only p between z=ell^5 and Y=X^(1/(32s)). All retained q_k+h_i are larger than Y for large X. The arithmetic large sieve at Q=floor(sqrt X) bounds the available candidates by O(X) divided by
```
sum_(d<=Q, squarefree, all p|d in (z,Y]) product_(p|d) nu(p)/(p−nu(p)).
```
This is the same [Montgomery–Vaughan Corollary 1](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=2) mechanism used in the [archived orange-density proof](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-ORANGE-DENSITY.md), applied here to a family with smaller shape entropy. The unrestricted sum is Z=product(1−nu(p)/p)^(−1). Under its normalized weights the expected log d is at most s sum_(p≤Y)log(p)/p ≤2s log Y=L/16 for large X, so at least half of Z survives the cutoff by Markov. Also
```
sum_(z<p<=Y) (s−nu(p))/p <= binom(s,2) log(2H)/(z log z)=o(1).
```
Each collision requires p dividing a nonzero offset difference, and log H=O(ell²). Mertens' estimates now give log Z≥s ell−O(ell log ell). The resulting uniform tuple count, allowing intervening primes, is X exp(−s ell+O(ell log ell)). This requires no conjecture about simultaneous primality.

Summing the tuple bound gives log(count/X) at most
```
log B + (log 2)m² − (2m+1)ell + O(ell log ell)
  = −c ell² + O(ell log ell).
```
Indeed m is within one of ell/log 2, and the large-gap contribution is O(X/B), matching the chosen exponent. PNT converts the theorem into a superpolylogarithmically small fraction of seams.

## Consequence for infinite covers

Within a dyadic interval of prime indices, mark a neighborhood of D=ceil(exp((c−epsilon)ell²)) gap positions around every clean cut, and mark the first and last D gap positions of the block. The displayed bound makes the marked count o(X/log X). Every unmarked site lies in a component extending at least D sites in either direction, since each intervening seam is dirty, hence traversed by an orange interval. Orange-overlap components are spans of touching **supports with shared gaps**, not a statement that the spans' deepest points are orange. This conclusion tolerates the possibility of a single infinite connected component, and does not assert it. That distinction is essential in trying to repair literal disjoint triangles into shared ancestry paths.

## Finite illustration of the necessary test

On 8,367 central primes from 100,000 through 199,699, the weaker cap-two, seed-binary test retained 468 seams at m=2, 40 at m=5, and 19 at m=9. These are only candidates, not certified clean cuts. The replay checks the stated deviation inequality as well.

```js
const assert=(x,msg)=>{if(!x)throw Error(msg)};
const prime=[...new Uint8Array(200001).fill(1)];prime[0]=prime[1]=0;for(let p=2;p*p<prime.length;p++)if(prime[p])for(let j=p*p;j<prime.length;j+=p)prime[j]=0;
const q=prime.flatMap((v,i)=>v&&i>=3?[i]:[]),g=q.slice(1).map((v,i)=>(v-q[i])/2);
function check(w){let z=w.slice();for(let j=1;j<w.length;j++){z=z.slice(1).map((v,i)=>Math.abs(v-z[i]));if(z[0]>2)return false;}return true;}
const counts=[];
for(let m=2;m<=9;m++){let kept=0,tested=0;for(let k=m;k+m<g.length;k++){const left=g.slice(k-m,k).reverse(),right=g.slice(k,k+m);if(q[k]<1e5||q[k]>=199700)continue;tested++;if(Math.abs(left[0]-right[0])>1||!check(left)||!check(right))continue;kept++;for(const w of [left,right])for(let i=0;i<m;i++)assert(Math.abs(w[i]-w[0])<=2*(2**i-1),"deviation");}counts.push([m,tested,kept]);}
console.log(counts);
```
