# At the growing-packet boundary the prime-weight error has a finite total bill

**PROVED for the existing packet certificate model.** Start with the [integral threshold atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/2f430f5810fa1510be5cc7401a9a786e11619263), the [one-mark gap](https://github.com/eliottcassidy2000/math/commit/0c8aa5f753d0fefa5022befc3786af8f3751cc4d), and the [weighted Turán bracket](https://github.com/eliottcassidy2000/math/commit/c418f7c0ed505ec89dafb364b9f6776544fe42ea). The open offset D(j)−2 can be expressed as a series of **ordinary** near-diagonal Turán constants. No choice of different prime palettes within the original construction can change its convergence.

Let k_j be the original growing ranks, s_j the actual reciprocal masses, M_j the largest reciprocal weight in packet j, and a_j=c/[j(log j)^2] as on [the unchanged board](https://github.com/eliottcassidy2000/math/commit/7281dda29c0787f004e4c903bad857fda5dee8c9). Define B_D=2^D D!, D(j)=max{D:B_D≤log j}. Allow any omission sequence 0≤J_j≤D(j) eventually and set r_j=k_j−J_j (then r_j≥2 eventually). Let τ(k,r) be the ordinary limiting minimum fraction of r-sets that cover every k-set, and F(k,J)=τ(k,k−J) binom(k,J).

**Exact finiteness criterion.** An integral guard bank covering a cofinite set of physical rows at these caps has finite bill iff
```
Σ_j a_j B_(J_j) F(k_j,J_j) < ∞.
```
In particular, at the fixed offset J_j=D(j)−2, let A_D be the a_j-weighted mean of F(k_j,D−2) over the plateau D(j)=D. The exact integral test is Σ_D A_D/D²<∞. A bound A_D=O(D^(1−η)) for any fixed η>0 would settle the remaining offset positively; a lower bound A_D≥cD eventually would settle it negatively. These are sufficient tests, not claims about the present state of Turán estimates.

**Proof.** The original private-prime argument forces every k-set to contain a pure guard in any finite bill. A smaller pure guard can be replaced by its r-extensions without increasing the total, since s_j≤1. Thus the global minimum converges exactly when the sum of the pure optimum costs C_j does. Put U_j=s_j^r/r! and E_j=e_r(P_j). The weighted bracket gives τ U_j−(U_j−E_j)≤C_j≤τ E_j, so the difference from τ U_j is between zero and U_j−E_j. Independent proportional draws give
```
U_j−E_j ≤ U_j binom(r,2) M_j/s_j.
```
This pointwise error need not be negligible for an arbitrary finite packet; the exact two-bank example in [the finite bill note](https://github.com/eliottcassidy2000/math/commit/e32d60672014b4431d29d5dfafeaf78719715e63) keeps a discrete imbalance term.

On the original growing board s_j^k/k! is between a_j and e a_j, and s_j=(1/2)(1+O(log(k+1)/k)). Uniformly for J≤D(j), this implies s_j^(−J)≈2^J up to two-sided absolute factors (indeed the ratio tends to one). Then U_j≪a_j B_J≤c/[j log j], and r≤k≪log j. Also s_j is bounded away from zero. Hence U_j−E_j≪M_j log j/j. The packets are disjoint, so their maximizing primes are distinct and Σ M_j²≤Σ_p 1/p²<∞. Cauchy–Schwarz with the square-summable sequence log j/j shows the **total** collision error is finite. This needs no monotone ordering of the chosen packets by prime size and no strengthened maximum-weight cutoff.

Finally τ U_j=(s_j^k/k!) s_j^(−J) J! F(k,J), giving the criterion. The a_j mass on a plateau D(j)=D has order 1/B_D by integral comparison; at offset two, B_(D−2)/B_D=1/[4D(D−1)]. Grouping the series proves the A_D formulation. The physical residues, moduli and activation thresholds are unchanged. This isolates the missing unweighted Turán estimate; it does not decide the offset or settle [Erdős #25](https://www.erdosproblems.com/25).

**Finite algebra check (Node.js).** In 360 small width-two instances, the exact bank-partition optimum obeys the one-sided collision sandwich (weights can be scaled homogeneously). The infinite summability step is the Cauchy–Schwarz proof above.
```js
let checked=0;
for(let n=3;n<=8;n++)for(let seed=1;seed<=24;seed++)for(let k=3;k<=Math.min(n,5);k++){
 const w=Array.from({length:n},(_,i)=>1+((i+1)*seed*(i+seed+2))%31);
 const s=w.reduce((a,x)=>a+x,0),M=Math.max(...w),Q=w.reduce((a,x)=>a+x*x,0),g=k-1;
 let minimum=Infinity;
 function go(i,S){if(i===n){minimum=Math.min(minimum,S.reduce((a,x)=>a+x*x,0));return;}
 for(let t=0;t<g;t++){S[t]+=w[i];go(i+1,S);S[t]-=w[i];}}
 go(0,Array(g).fill(0));const cost2=minimum-Q,ideal2Num=s*s;
 if(g*cost2>ideal2Num || ideal2Num-g*cost2>g*Q || Q>M*s)throw Error(JSON.stringify({n,seed,k}));
 checked++;
}
console.log(checked);
```
