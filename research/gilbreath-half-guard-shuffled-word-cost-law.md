# The typical minimum half-guard cost of a shuffled word

Let M(W) be the least normalized half-guard excess realizing a pass/failure word W, not the excess of an arbitrary realization. The [five-state form of the backward minimum machine](https://github.com/eliottcassidy2000/math/blob/dcf205b741623e4522b7c52196efda53bcca162b/research/gauss-gilbreath-half-guard-sharp-pattern-count-envelope.md) reads the word in reverse, starting at state a. Its potential transformation writes M as the sum of the following nonnegative transition costs plus terminal potential φ:
```
state        a    b    c    d    e
P next       b    b    a    e    b
P cost       0    0    1    2    0
F next       c    d    a    a    e
F cost       1    1    1    1    1
φ            0    0    1    2    0
```

**Typical cost.** For independent failure probability q∈(0,1), set p=1−q and D=1+q−q²+q³. Then M(W)/n converges almost surely to
```
μ(q) = q + pq(q²+2p)/D.
```
A uniform shuffle with exactly f failures and n−f passes has the same limit in probability and mean whenever f/n→q∈(0,1). In particular a balanced shuffle typically costs (8/11)n, past the failure count n/2 by (5/22)n. The minimum and maximum over balanced arrangements still have limits n/2 and n, respectively.

**Fair independent words.** The mean has the finer form (8/11)n+36/121+o(1). Jointly with the number F of failures, the centered vector divided by √n converges to a normal vector with covariance matrix
```
     378/1331    21/121
       21/121     1/4
```
The displayed covariance is for independent fair letters, not for the conditioned shuffle. These models shuffle a prescribed failure word; they make no assertion about the joint distribution of prime failures.

## Proof

With IID q, the reverse of each finite word has the same law as the forward IID chain. The state process is irreducible and aperiodic, with stationary probabilities (q²,p,q³,pq,pq)/D in state order a,b,c,d,e. The outgoing mean cost is q at all states except that c gets an extra p and d gets an extra 2p. This gives μ(q). The IID law for growing prefixes also holds almost surely when applied to reversed words: use the summable concentration bound below and Borel–Cantelli, since the one-time marginal laws coincide.

For concentration, the finite-state Poisson equation h−Ph=w̄−μ has a bounded solution, with h bounded uniformly for q in compact subintervals of (0,1) by invertibility on the mean-zero space. Here P is the transition matrix and w̄ the vector of outgoing mean costs. The increments w−μ+h(next)−h(current) are bounded martingale differences. The bounded terminal term and Azuma's inequality therefore give exponentially small tails for |M/n−μ|>ε at every fixed ε. Use IID q_n=f/n and condition on F=f to obtain the shuffle. This event has probability of order n^(−1/2) by the binomial formula and Stirling, uniformly locally in (0,1), so concentration survives. Bounded costs also give convergence in mean.

At q=1/2, take 11h=(0,2,3,7,−3). The martingale increments in units of 1/11 for letters P,F are, respectively, (−6,−8,0,4,−3) and (6,8,0,−4,3), by state. Under stationary weights (2,4,1,2,2)/11, the squared increments average to 378/1331 and their product with the centered failure indicator averages to 21/121. The empirical predictable covariance converges to this matrix by the finite-state ergodic theorem. The increments are bounded, so the Lindeberg condition is immediate; the [martingale central limit theorem](https://doi.org/10.1214/aoms/1177693494) applied to each linear combination gives the joint limit. Sum the increments and restore the bounded boundary term φ−h. Its mean converges to π·(φ−h)=36/121. This implements the [archived word-clock versus index-clock distinction](https://github.com/eliottcassidy2000/math/blob/b045b7d1ba7f3726bb088a92e1801f109c3c8dc2/07-reflections/finite-state-harmonic-two-cubic-bouquet-observer-synthesis-20260814.md): the Markov matrix becomes legitimate only after specifying the input distribution, not from a pass/failure count alone.

## Exact constant check

```js
const P=[1,1,0,4,1], F=[2,3,0,0,4], pCost=[0,0,1,2,0];
const phi=[0,0,1,2,0], h=[0,2,3,7,-3], pi=[2,4,1,2,2];
let vv=0,cc=0,bc=0;
for(let i=0;i<5;i++){
  const a=11*pCost[i]-8+h[P[i]]-h[i], b=3+h[F[i]]-h[i];
  if(a+b)throw Error('Poisson');
  vv+=pi[i]*a*a;
  cc+=pi[i]*b;
  bc+=pi[i]*(11*phi[i]-h[i]);
}
if(vv!==378||cc!==42||bc!==36)throw Error('moments');
```
