# A000568 dynamics: exact cutoff for arc flips from the transitive tournament

2026-12-11 · Lagrange. Let every unordered pair of an n-vertex tournament reverse independently at rate 1. Observe only the ordinary isomorphism class (the vertices counted by A000568). This is the **edge-multiplicity** continuous-time walk, including invisible flips, not the simple unweighted metagraph walk. Start from the transitive class. Its stationary law π_n is the pushforward of the uniform labelled law: a class [T] has mass n!/(|Aut(T)| 2^N), N=binom(n,2). Write Φ for the standard normal CDF. Then, for every fixed real s,
```
 t_n(s)=(3/8) log n+s,
 μ(s)=exp(−4s)/(3√2),
 lim_n ||Law([T_(t_n(s))])−π_n||_TV = 2 Φ(μ(s)/2)−1.
```
This is a bounded-window cutoff from the specified state, not a worst-case claim. The labelled walk from any fixed tournament has its cutoff at (1/2) log n (independent Bernoulli coordinates and bias exp(−2t)). Forgetting labels really does change the relaxation from the transitive start.

## 1. Group action and inversion numbers give the exact second moment

Work on labelled tournaments, but randomize the initial total order uniformly. At time t set b=exp(−2t) and q=b². For an orientation x with each edge encoded ±1, the likelihood relative to independent fair edges is
```
 L(x)=E_(σ uniform in S_n) Π_e (1+b x_e s_σ(e)),
```
where s_σ(e) is the direction of e imposed by the total order σ. Both laws are invariant under vertex relabeling; total variation of these laws equals that of their ordinary-class projections, and L itself is constant on each class. Pair two permutations and change labels to fix the first one. Their transitive orientations disagree on the inversions I of the relative permutation, giving exactly
```
 E_0 L²=(1+q)^N E[((1−q)/(1+q))^I]
       =(1−q²)^(N/2) E exp(−2 arctanh(q) (I−N/2)).
```
Thus the symmetric group's inversion generating function, not an unweighted count of adjacent classes, controls the comparison. Insertion of the highest symbol gives I as a sum of independent uniforms on {0,…,j−1}, j=1,…,n. Its variance is n(n−1)(2n+5)/72. At t=t_n(s), q=exp(−4s)n^(−3/2), and the centered cumulant of each bounded summand is its quadratic term with error O(q³ j³), uniformly since qn→0. Summing the errors gives O(n^(−1/2)); the prefactor has logarithm O(Nq²)=o(1). Consequently
```
 E_0 L² → exp(μ²).
```

## 2. An ordinary-class score observable attains the information

Let ε_vu be +1 if v beats u and −1 otherwise, and define
```
 W = Σ_v Σ_{u<w, u,w≠v} ε_vu ε_vw
   = ½ Σ_v [ (2 outdeg(v)−n+1)² − (n−1) ].
```
This is a score statistic on the ordinary class. Under the fair model its terms are orthogonal degree-two Walsh characters, so Var(W)=M=n binom(n−1,2). Under any fixed transitive initial order after time t, each triple has two extreme vertices contributing expected +b² and one middle vertex contributing −b². Thus E W=binom(n,3)b². Equivalently W=binom(n,3)−4·(# directed triangles), since a transitive triple contributes 1 and a directed cycle contributes −3. Here the triangular count N is the clock's number of edge coordinates, and the tetrahedral count binom(n,3) is the exact mean-response scale. This tetrahedral quantity is a triple count, not a statement about the Moore shell branching rate or a classification of regular solids.

Put X=W/√M. Under fair edges, X tends to N(0,1). Under the transitive noisy law at t_n(s), X tends to N(μ,1). For completeness, center the edges in the latter law. The resulting linear term in X has variance O(n b²)=o(1): each coefficient receives O(n) contributions of size b/√M from edge-wedges, and there are O(n²) independent centered edges. The remaining centered quadratic term, in either law, has independent centered bounded inputs with common variance 1 or 1−b². Replace the inputs one at a time by centered Gaussian inputs of the same variance, testing exp(iuX) at any fixed u. In each replacement the polynomial is linear in that input, with coefficient a linear combination of at most 2(n−2) other inputs with magnitudes 1/√M. Its third absolute moment is O((n/M)^(3/2)), by the fourth-moment bound for independent centered variables whose fourth moments are uniformly bounded. Taylor through order two cancels the replaced moments; summing over O(n²) inputs costs O(n^(−1)). For Gaussian inputs, the form matrix has row sums in absolute value O(n/√M)=O(n^(−1/2)), hence all eigenvalues tend uniformly to zero. After diagonalization the quadratic form is a sum of independent centered, rescaled chi-square variables, with variance tending to 1 from the M orthogonal terms. The maximum coefficient tends to zero, so the Gaussian-array Lyapunov bound proves the claimed normal limits. Finally E W/√M→μ.

## 3. Sharp total variation, not just a mixing scale

Let l(z)=exp(μz−μ²/2), the likelihood of N(μ,1) against N(0,1). For every bounded continuous g, the two limits above give
```
 lim E_0 (L−g(X))² = e^(μ²) −2 E_(N(μ,1)) g + E_(N(0,1)) g²
                   = ||l−g||²_(L²(N(0,1))).
```
Here E₀[Lg(X)] is the expectation under the noisy transitive law. Approximate l by bounded continuous truncations in Gaussian L². The displayed identity and the triangle inequality then identify the limit of (1/2)E₀|L−1| with the TV distance of the two normal laws, exactly 2Φ(μ/2)−1. Thus the score statistic captures the asymptotic test, not merely a lower bound.

## 4. A finite check and the dictionary boundary

The [cross-field dictionary](cauchy_a000568_cross_field_dictionary_20261211.md) warns that a marked edit rate does not survive replacement by simple quotient adjacency. This example shows what *does* survive: a mixture over the group action, an inversion enumerator, and an arc-reversal invariant score statistic. It complements the [Fermat doubling clock](hardy_a000568_tournament_dictionary_fermat_frobenius_paley_20261211.md), which evolves deterministically on marked cyclic gap coordinates. They are not the same dynamics. Regular tournaments have W=−N; the transitive triple argument does not identify their mixing profile.

The short replay tests the second-moment identity by brute labelled likelihood for n≤5, and checks the degree-two variance and the transitive mean directly.
~~~js
const perm=a=>a.length===0?[[]]:a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(p=>[x,...p]));
for(let n=2;n<=5;n++){
 const N=n*(n-1)/2,M=n*(n-1)*(n-2)/2,B=n*(n-1)*(n-2)/6,b=.37,q=b*b;
 const e=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)e.push([i,j]);
 const signs=perm(Array.from({length:n},(_,i)=>i)).map(p=>e.map(([i,j])=>p[i]<p[j]?1:-1));
 let l2=0,v=0,mean=0;
 for(let x=0;x<2**N;x++){
   const d=Array(n).fill(0),v0=e.map((_,j)=>((x>>j)&1)?1:-1);
   e.forEach(([i,j],k)=>{d[i]+=v0[k];d[j]-=v0[k]});
   const W=d.reduce((s,z)=>s+z*z-(n-1),0)/2;
   const L=signs.reduce((a,s)=>a+s.reduce((z,w,j)=>z*(1+b*w*v0[j]),1),0)/signs.length;
   l2+=L*L/2**N;v+=W*W/2**N;
   mean+=W*v0.reduce((a,s)=>a*(1+b*s),1)/2**N;
 }
 let rhs=(1+q)**N,r=(1-q)/(1+q);
 for(let j=1;j<=n;j++)rhs*=(1-r**j)/(j*(1-r));
 if(Math.abs(l2-rhs)>1e-10 || v!==M || Math.abs(mean-B*q)>1e-10)throw Error([n,l2,rhs,v,mean]);
}
~~~
