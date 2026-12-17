# The full drift budget with exact shorter-word fairness

The [sharp constant-run frontier](https://github.com/eliottcassidy2000/math/blob/6a7ee66446e44d1314ec209107bebc31453c7cc7/research/gilbreath-fair-short-blocks-sharp-constant-run-drift-frontier.md) has a sharp multidimensional extension when every (b−1)-word is fair. In this case the drift cost of **any** changes to the b-word frequencies, and the attainable range of **any linear test** on b-words at a given drift budget, are explicit. This is a stationary model, not an arithmetic assumption on prime gaps.

## Independent checkerboards

Let F(a,u,c) be the stationary frequency of b-word auc where a,c∈{0,1} and u has length b−2. For each u its 2-by-2 frequency block has both row sums and both column sums 2^(1−b). Indeed the rows sum to the frequencies of au and the columns to those of uc. Hence for q=2^(−b) the block must be

    F(a,u,c) = q + (−1)^(a+c) δ_u,       |δ_u|≤q.

Conversely any such choices define stationary edge flows on the (b−1)-word de Bruijn graph. Dividing by its uniform state masses gives a stationary order-(b−1) Markov chain realizing them exactly. Ergodicity is not required.

The least mean absolute conditional bias among stationary processes with these word frequencies is exactly 4 Σ_u |δ_u|. For each (b−1)-history au, conditioning the full-past mean onto that suffix yields a bias whose probability-weighted magnitude is |F(a,u,0)−F(a,u,1)|=2|δ_u|. Jensen gives the lower bound after summation over a,u. The constructed Markov process attains it since its bias depends only on au.

Thus suppressing **any** one b-word to λ≤q costs exactly 4(q−λ), even for the exceptional words of the [unconstrained barrier](https://github.com/eliottcassidy2000/math/blob/c27d44a759fd1ef3f6f0e7d72142847445549f7c/research/gilbreath-local-drift-exact-forbidden-word-cost.md). For a simultaneous list of forbidden b-words, feasibility means that within each affected u-block the forbidden cells all lie on the same checkerboard diagonal. If feasible, each affected interior u costs exactly 4q, whether it names one forbidden word or two; if both diagonals are hit, the demands are inconsistent even with arbitrary drift.

## Exact profile for a whole test

For a real report G on b-words, put Δ_u=G(0,u,0)+G(1,u,1)−G(0,u,1)−G(1,u,0). Its expected change from fair is Σ_u Δ_u δ_u. For a mean absolute bias cap ε∈[0,1], the maximizer uses the signs of Δ_u and spends ε/4 in decreasing order of |Δ_u|, at most q per u; the minimizer has the opposite signs. This follows by an exchange moving any positive spend from an unsaturated smaller coefficient to a larger one. In particular:
    
* A report ignoring either endpoint has no drift sensitivity at all with these fair contexts.
* The odd-parity indicator on all b consecutive bits has |Δ_u|=2 at each interior u, so its exact range is [1/2−ε/2,1/2+ε/2]. Forcing every consecutive b-bit parity even while keeping all shorter marginals fair costs full bias 1, very different from suppressing one word.
    
This does not give the same range for arbitrary spaced inputs, overlapping conditional statistics, or only approximate shorter-word fairness. Compare the [sliding cube dual-distance card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-sliding-cube-dual-distance.md), where a parity is invisible to many named one-window marginals. Here every step must preserve chronological context frequencies, and the cost counts conditional predictability.

## Replay

The following checks sample checkerboards through b=10, including the exact parity objective. The proof works for arbitrary real masses and tests.

```js
for(let b=2;b<=10;b++){
 const N=1<<b,H=N>>1,Q=N>>2;
 const counts=Array.from({length:N},(_,w)=>1+((w&1)===(w>>(b-1))?1:-1)*(1+((w>>1)%Q)%2)/2);
 let cost=0;
 for(let v=0;v<H;v++){
  if(counts[2*v]+counts[2*v+1]!==2||counts[v]+counts[v+H]!==2)throw Error('margins');
  cost+=Math.abs(counts[2*v]-counts[2*v+1]);
 }
 const dd=Array.from({length:Q},(_,u)=>(1+u%2)/2);
 if(cost!==4*dd.reduce((s,x)=>s+x,0))throw Error('cost');
 let odd=0;
 for(let w=0;w<N;w++){let k=w,p=0;for(;k;k&=k-1)p^=1;if(p)odd+=counts[w]}
 const derived=H+dd.reduce((s,x,u)=>{let p=0;for(let z=u;z;z&=z-1)p^=1;return s+(p?2:-2)*x},0);
 if(odd!==derived)throw Error('parity objective');
}
console.log('checked b=2 through 10');
```
