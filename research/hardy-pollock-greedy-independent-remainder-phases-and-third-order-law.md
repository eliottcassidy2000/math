# The deeper Pollock greedy remainder phases are asymptotically independent

Start from [the eventual exact least-total-index greedy rule](https://github.com/eliottcassidy2000/math/blob/3b6ea15b3f08b9844c38b571fc96bdd38e0018d5/research/pollock-exact-eventual-greedy-index-optimum-and-second-order-law.md). This concerns **total index cost**, not the minimum number of summands. The theorem below applies separately to all five figurate cubics, with repeats or with distinct indices.

Let f(n)=a n³+O(n²), a>0. Run the unrestricted largest-index peeling algorithm: N₀=N, k_i=max{k:f(k)≤N_i}, N_(i+1)=N_i−f(k_i). At a zero remainder extend by zero. Define the i-th phase
`U_i=N_(i+1)/(f(k_i+1)−f(k_i))`.
For N uniform through X, any fixed finite list of phases converges jointly as X→∞ to **independent uniform variables on [0,1]**. That independence is asymptotic, not a claim about a particular greedy orbit.

## Why the phases separate

Fix the leading cell f(n)≤N<f(n+1). Its remainder runs over every integer in [0,L_n−1] with L_n=f(n+1)−f(n). Imposing U₀≤u truncates this remainder to a *uniform integer prefix* of length uL_n+O(1). By the same argument at the next level, and induction in any fixed rectangle of phase thresholds, the deeper phases on that prefix approach the required product measure once its length tends to infinity. Averaging over complete outer cells gives the product law; the last incomplete cell has only O(X^(2/3)) integers. Threshold zero follows by monotonicity. For the first two phases there is a simple uniform error O(X^(−2/9)): in a prefix of length K the last partial inner cell has O(K^(2/3)) points, and each complete inner cell incurs at most one rounding error.

At any fixed depth the raw remainders tend to infinity in probability, using the phase law and L_n≈3a n². Thus the finitely many exceptional remainders in the distinct-index optimum rule are negligible at any fixed number of greedy peels. Where the exceptions do not occur, the exact optimal cost genuinely peels those raw largest indices in order.

## Third-order law and the subsequent fixed orders

Write S(N) for the optimum total index, n=k₀ and j=k₁. Then
```
(S(N)−n−j) / n^(4/9)   converges in law to   3^(5/9) U^(2/9) V^(1/3)
```
for independent uniforms U,V. Indeed j/n^(2/3) approaches (3U)^(1/3), and the remaining optimal cost divided by j^(2/3) approaches (3V)^(1/3). The latter follows from the leading estimate for the optimum on that remainder, with a negligible error on the scale used. Consequently for 0≤w≤1 the third-order limiting CDF at `t=3^(5/9)w` is **3w³−2w^(9/2)**: integrate min(1,w³/u^(2/3)) over u∈[0,1].

More generally, after peeling through k_(d−1), the normalized remaining cost on the scale n^((2/3)^d) has limit
```
3^(1−(2/3)^d) · ∏_(i=0)^(d−1) U_i^((2/3)^(d−1−i)/3).
```
The proof just iterates the cube-root and uses the fixed-dimensional phase law. The statement makes no uniform claim when d grows with the target.

## Checks

The first check counts the two-phase rectangle exactly within selected complete tetrahedral cells (the cutoff in each inner cell is exact). The second checks the product-law integration by a monotone Riemann sum.

```js
const f=n=>n*(n+1)*(n+2)/6;
const rect=(stop,v)=>{
 let got=0;
 for(let j=0;f(j)<stop;j++){
  const len=f(j+1)-f(j),take=Math.min(stop-f(j),len);
  got+=Math.min(take,Math.floor(v*len)+1);
 }
 return got;
};
let tested=0;
for(const n of [100,200,400,800,1600])for(let u=1;u<=7;u++)for(let v=1;v<=7;v++){
 const L=f(n+1)-f(n),a=u/8,b=v/8,K=Math.floor(a*L)+1;
 const exact=rect(K,b)/L;
 if(Math.abs(exact-a*b)>4*Math.pow(L,-1/3))throw Error("rectangle");
 tested++;
}
function cdf(w){return 3*w**3-2*w**4.5;}
for(const w of [.2,.4,.6,.8,.95]){
 let s=0; const N=10000;
 for(let i=0;i<N;i++){const u=(i+.5)/N;s+=Math.min(1,w**3/u**(2/3));}
 if(Math.abs(s/N-cdf(w))>1/N)throw Error("product law");
}
console.log({tested});
```
