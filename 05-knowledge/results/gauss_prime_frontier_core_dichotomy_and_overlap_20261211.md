# A graph-core dichotomy for prime-alphabet frontier clocks

The [frontier difference matrix](https://github.com/eliottcassidy2000/math/commit/b23aaba0ef4b26928dbcd366da91b74a5e67c6f7) has spectral radius 1 on a prime alphabet **if and only if each farthest-input slice is a permutation**. There is no intermediate persistent fastest increment at prime order. Composite alphabets can have such increments. For 0<ρ<1 the [overlapping binary witness argument of Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1797027108271739) extends to the entire difference matrix and removes the factor P in the denominator of the return bound.

## Prime order and a loopless graph core

Let g_v(u)=g(u,v) be a farthest-input slice on F_p and Q the substochastic transition on nonzero increments. A finite substochastic matrix has radius one only if it has a nonempty closed communicating class with no leakage: equivalently some nonempty S of its states has every positive successor inside S and every row sum there equal to one. This follows by making zero absorbing and decomposing the finite chain into transient and closed classes. Our probabilities are positive for each of the finitely many pairs (u,v), so the condition says

    g_v(u+a)−g_v(u) ∈ S whenever a∈S, for every u,v.

Then every g_v is an endomorphism of the loopless undirected Cayley graph with connection set S∪(−S). To see that this forces injectivity, use the prime case of the [Hahn–Tardif core divisibility lemma](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v20i2p45). Here is the short Cayley proof. Choose a graph endomorphism e of minimum image size r and let A be its image. For every translation t, e is injective on A+t: otherwise e τ_t e has smaller image. Hence every fiber of e meets every translate A+t exactly once. Double count these intersections for a fixed fiber to get r times its size equal to p. As the graph has an edge and no loops, r≥2, so primality forces r=p. Therefore no slice can be noninjective. Conversely, if all slices are permutations, no nonzero increment can die, so Q is stochastic.

For a quantitative elementary separation when a slice is nonpermutive, from each state there is a path of at most p−1 steps to zero. Every positive transition, including the one to zero, has probability at least p^(−R). Therefore each row of Q^(p−1) sums to at most 1−p^(−R(p−1)), and
    ρ ≤ (1−p^(−R(p−1)))^(1/(p−1)).
This is not generally the optimal separation.

The prime condition matters. On Z/4Z the unary slice f=[0,0,2,2] preserves the nonzero increment 2 in every context and kills or changes odd increments, despite not being a permutation. More generally on Z/mZ with composite m, take any proper nontrivial subgroup and map each of its cosets onto that subgroup equivariantly under its translations. This fixes all increments in the subgroup and need not permute the full alphabet.

## Matrix overlap bound

Work under independent uniform seed digits, and let L=RP. At start i let E_i be the event that a specified increment a reaches i+L and that the unperturbed reader discrepancy is nonzero. Its probability β is at least (Q^P 1)_a/2 by the measure-preserving change of the starting digit. It is measurable through i+L−1, since the reader seed digit cancels. For 0<d<L expose all digits through i+L−1. In the later witness E_(i+d), at least floor(d/R) complete frontier-input blocks are still fresh. At the start of those blocks the difference may be arbitrary, but their independent uniforms give

    Pr(E_i and E_(i+d)) ≤ β · max_a (Q^floor(d/R) 1)_a.

No independence of the two overlapping prefixes is assumed. Put B=1+2R Σ_(s≥0) max_a (Q^s 1)_a, finite if ρ<1. Use all L starts in a block of 2L seed digits. Its witness count X satisfies E[X]=Lβ and E[X²]≤B Lβ. Hence a block hits with probability at least Lβ/B. For N≥4RP there are at least N/(4RP) independent such blocks, yielding

    Pr(return at step P on an N-digit prefix) ≤ exp(−Nβ/(4B)).

For a Perron starting increment and 0<ρ<1, this is exp(−c_g Nρ^P) with a gate-dependent positive constant. At N=2^k, test only the largest p-power P below (log N−log log log N−C_g)/|logρ|. With C_g large, the error is summable in k. Monotonicity of the period across adjacent dyadic prefix lengths only costs a bounded change to the threshold. Therefore almost surely the period eventually exceeds that threshold. When ρ=1 on a prime alphabet, apply the earlier reverse permutive scan for a linear lower scale. These are lower bounds on random finite-prefix periods; they do not settle the maximum prefix length returning at horizon 256.

## Small independent enumeration

Test all normalized unary slices on primes through 7 and the mod-four counterexample. The test prunes increments that can leave the current nonzero set until stabilized. The prime counts of surviving slices are 1,2,24,720.

```js
function coreTest(m,f){
 const S=Array(m).fill(0);for(let d=1;d<m;d++)for(let a=0;a<m;a++)S[d]|=1<<((f[(a+d)%m]-f[a]+m)%m);
 let C=(1<<m)-2;
 for(;;){let next=C;for(let d=1;d<m;d++)if((C>>d&1)&&(S[d]&~C))next&=~(1<<d);
  if(C===next)return C;C=next;
 }
}
for(const p of [2,3,5,7]){
 let count=0;
 for(let w=0;w<p**(p-1);w++){
  let z=w;const f=[0];for(let j=1;j<p;j++){f.push(z%p);z=Math.floor(z/p);}
  const core=coreTest(p,f),bij=new Set(f).size===p;
  if(!!core!==bij)throw Error("core dichotomy");
  count+=+bij;
 }
 console.log(p,count);
}
if(coreTest(4,[0,0,2,2])!==4)throw Error("composite contrast");
```
