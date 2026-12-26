# Critical marked Collatz excursion: the exact post-return bit-budget crossover

**PROVED**, in the positive-integer source census for the explicit one-recharge return family, at each fixed trailing-one level t≥1. Not a statement that the full Syracuse process is independent, nor a bound on all subsequent returns.

The [one-recharge family](https://github.com/eliottcassidy2000/each-problem/commit/e1ae6792068eea7e8d1a71515c029d67a3f4f179) writes n=2^t m−1, m odd and positive, and pins the exact class
```
3^t m ≡ 1+2^u(2^T−1) mod 2^(u+T+1), u≥1, T≥t.
```
The first return to t occurs at T native odd steps. Its endpoint n' satisfies
```
n'+1 = [3^T(n+1)+2^t 3^(T−t)(2^u−1)]/2^(T+u).
```
Let p=log 2/log(3/2), the critical marked moment exponent. Sample marked n≤X with t(n)=t with probability proportional to R(n)^p, R(n)=n'/n. This is a probability *on original sources*, not endpoint size weighting. Put L=floor(log₂X). For k≥0 mark the k further low bits of the odd coordinate at the return:
```
z=( (n'+1)/2^t − 1 )/2 mod Q, Q=2^k.
```
Write P_X for the actual joint law of (u,T,z), and U_X for the law having the same (u,T) marginal but a conditionally independent uniform z in Z/QZ.

**Exact crossover:** uniformly in integer k≥0 as X→∞, t fixed,
```
d_TV(P_X,U_X) = min(1,k/L)+O_t(1/L).
```
Thus fixed future marks (or k=o(log X)) are asymptotically independent of the named first-return mark after critical tilting; for k~λ log₂X with 0<λ<1 the error is asymptotically λ, and for k≥(1+o(1))log₂X the error tends to one. A first return restores t but does not restore the already spent binary address precision.

## Exact finite fiber

The natural source count conditioned on t is D=X/2^(t+1)+O(1). Within each (u,T), sources form one consecutive progression of step 2^(t+u+T+1), with M=D 2^(−u−T)+O(1) actual members. The endpoint formula increments n' by 2^(t+1)3^T along this progression. Therefore z changes by the odd unit 3^T mod Q, and the M residues fill floor(M/Q) complete cycles and one interval in this permuted residue ordering.

If all sources in this fiber are equally weighted, let s=M mod Q. The exact TV from uniform is
```
d(M,Q)=s(Q−s)/(MQ)  (M>0).
```
Indeed s residues have count floor(M/Q)+1, all others floor(M/Q). In particular d=1−M/Q for M≤Q, and d≤Q/(4M) for M≥Q. Neither assertion uses independence between successive visits of one positive trajectory.

## The critical tilted marginal

Replace R^p by the fiber-constant slope weight w(u,T)=2^T 2^(−pu). As in the cited moment proof, existing fibers have u+T≤L+C_t and R^p−w≥0 with conditional mean O_t(1); the mean of w is L/(2^(p+1)−1)+O_t(1). One may also see the pointwise carry bound directly: (R^p−w)≤C_t 2^T 2^(−pu)2^u/n, and 2^(u+T)≤C_t n. The TV between normalized R^p and w weighted source measures is O_t(1/L). Passing to joint marks or uniformizing a conditional last coordinate is a stochastic map, so replacing the genuine tilt by w changes the claimed TV by O_t(1/L).

The unnormalized w fiber weight divided by D is
```
2^(−(p+1)u) + O(2^T 2^(−pu)/D).
```
On u+T≤L+C_t the sum of absolute errors is O_t(1), by summing first over T. Replacing this triangle with u≥1,t≤T≤L also costs O_t(1): the missing or extra strip has width ≤u+C_t at each u and ∑(u+C_t)2^(−(p+1)u)<∞. Include zero-count fibers in the triangle for the comparison using the same uniform count error. On normalization the (u,T) marginal is within O_t(1/L) TV of the product: u geometric on positive integers with ratio 2^(−(p+1)), T uniform on {t,...,L}. This sharpens the critical scalar moment into a named two-mark law.

## Finite precision cutoff and uniform error in k

Under the slope tilt, conditional on an occupied fiber, d(M,Q) is exact, and the joint TV is its mean. Set b=log₂D−u−k. For T≤b−1, M0=D2^(−u−T)≥2Q, so M≥M0/2 and d≤Q/(4M)≤2^(T−b)/2. Sum over those T to get a bounded geometric error to the value zero. For T>b+1 and Q≥2, M≤M0+1≤Q, so 1−d=M/Q≤2^(b−T)+1/Q. Only T≤L+C_t−u can be occupied; the length of this range above b is at most k+O_t(1). Its total error to one is O_t(1) since (k+1)/2^k is bounded. There are at most three intermediate T. For comparison on empty fibers define d artificially as 1_{T>b}, which changes no slope-weighted mean. For k=0 the distance is identically zero.

Thus for each u the sum of errors between d and 1_{T>b} on t≤T≤L is O_t(1), uniformly in k,u (empty fibers incur zero error). Average under the product (u,T), using the marginal TV bound. The fraction of t≤T≤L above b is min(1,k/L)+O_t((1+u)/L), since log₂D=L+O_t(1). Geometric u has bounded mean, proving the uniform O_t(1/L) result.

## Consequence and limit of the claim

A fixed future cylinder at the returned trailing-one level has the correct conditional Haar probability, even under the critical moment bias and jointly with the original mark. Growing future read budgets retain an exact source census obstruction: near the top of the critical T distribution there are too few original sources per named excursion to cover future residues. The finite proof does not bound the whole next excursion, nor transfer the rare small-fiber error to all positive integer trajectories. This is the missing common-source distinction, not a probabilistic descent argument.

Archive links: [October atomic source/carry reset ledger](https://github.com/eliottcassidy2000/math/blob/9b4e1d914b0c90a34822b44105ba7215e0e34c90/05-knowledge/results/atomic_tail_reset_20261029/ATOMIC.md) keeps original-source weights and exact affine lifts; [the same month's seven-return recursion](https://github.com/eliottcassidy2000/math/blob/9b4e1d914b0c90a34822b44105ba7215e0e34c90/05-knowledge/results/seven_return_native_recursions_20261029/COLLATZ.md) distinguishes the marked return from original-source descent. The current [carry-free product gap](https://github.com/eliottcassidy2000/each-problem/commit/a9c0ee9e8c058a8c7dd6d0fe685cfb0c8f1befbb) likewise retains actual digit identity instead of assuming marginally uniform reads align. [Residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) is the reusable marked-lift framework.

## Finite exact residue count replay

The following enumerates actual native steps at L=10,14,18 and t=1,2,3. Checks the formula for TV on each occupied fiber, using five k values, not the limiting proof.

```js
function v2(n){let k=0;while(n%2===0){n/=2;k++}return k}
function S(n){let a=3*n+1,k=v2(a);return [a/2**k,k]}
let checked=0,balerr=0;
for(let L of [10,14,18])for(let t of [1,2,3]){
 const X=2**L,groups=new Map;
 for(let n=2**t-1;n<=X;n+=2**(t+1)){
  let y=n;for(let i=1;i<t;i++)y=S(y)[0];
  let [z,v]=S(y),u=v-1,T=v2(z+1);if(u<1||T<t)continue;
  for(let i=t;i<T;i++)z=S(z)[0];
  let p=(z+1-2**t)/2**(t+1),key=u+","+T;
  if(!groups.has(key))groups.set(key,{u,T,p:[]});groups.get(key).p.push(p);checked++;
 }
 for(let k of [0,Math.floor(L/4),Math.floor(L/2),L,2*L]){
  let Q=2**k;
  for(let g of groups.values()){
   let hist=new Map;for(let p of g.p){let r=p%Q;hist.set(r,(hist.get(r)??0)+1)}
   let M=g.p.length,s=M%Q;
   let empirical=([...hist.values()].reduce((s,c)=>s+Math.abs(c/M-1/Q),0)+(Q-hist.size)/Q)/2;
   if(Math.abs(empirical-s*(Q-s)/(M*Q))>1e-9)balerr++;
  }
 }
}
console.log({checked,balerr}); // { checked: 91726, balerr: 0 }
```
