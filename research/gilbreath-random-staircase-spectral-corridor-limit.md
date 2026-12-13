# The random staircase's endpoint corridor has a spectral variational limit

This strengthens [the geometric-gap lower staircase](https://github.com/eliottcassidy2000/math/blob/49178e3e0d8139937243e5712d06fa1e4a890d6c/research/gilbreath_perpendicular_random_staircase_and_parity_ghosts_20261213.md). Its logarithmic depth constant improves from 1/log(49/13) to at least 1/log(500/153), approximately 0.84447. It remains a random-model theorem, not a prime theorem. The improvement is from a variable-width spectral corridor, not new numerical sampling of apices.

## The continuum rate

In a dyadic annulus with geometric scale μ, require all t unmarked suffix entries divided by μ to occupy bounded bins of width δ. Allow bins a,b to follow each other when |a−b|<k. Then all first suffix differences are at most kδμ up to rounding and all later ones are also at most that. The one exceptional left endpoint can pay this cost t times plus a bounded starting fee: if the first suffix entry is at most Lμ, take endpoint height at least Lμ+(t−1)kδμ+2, rounding upwards if needed. The true apex is at least two by iterated subtraction with no reflection.

Set b=kδ. In the limit of fine bins and large bounded support, the suffix condition has the transfer operator
```
(K_b f)(x) = ∫_[0,∞) 1{|x−y|≤b} f(y)e^(−y) dy.
```
It is compact self-adjoint on L²(e^(−x)dx), with nonnegative kernel. Its norm λ(b) is the top Rayleigh value (replace a candidate by its absolute value). Finite bin restrictions are self-adjoint in the bin masses and converge in Hilbert–Schmidt norm to K_b, by dominated convergence, using b fixed and kδ=b. Equivalently, the t-th root rate of the limiting exponential-tape suffix event is λ(b): the upper bound follows from the operator norm; for the lower bound use any finite restriction and its strictly positive top eigenvector. The exceptional endpoint pays e^(−b) per step. Thus the best exponential rate obtainable by this particular adjacent-difference certificate is
```
R = max_(b>0) e^(−b) λ(b).
```
The maximum exists: continuity in b follows by Hilbert–Schmidt convergence; λ(b)≤sqrt(1−e^(−b)) from the squared Hilbert–Schmidt norm, and e^(−b)λ(b) goes to zero at both ends. In particular R≤2/(3 sqrt(3)); this is only a bound on this certificate, not on all orange events.

## A rational lower certificate and its consequence

Choose exp(−δ)=97/100, 63 bins, and k=18. With masses w_j=(3/100)(97/100)^j, the transition matrix is M_ij=w_j when |i−j|<18 and zero otherwise. The positive integer vector in the replay verifies (97/100)^18 Mv > (153/500)v entrywise. This also proves R>153/500 because the transfer for the continuous interval contains every allowed bin pair.

For the geometric inputs, the bin masses converge uniformly in each dyadic annulus to these w_j. The displayed strict inequality survives the rounding of bins and those variations, as does the product with the endpoint factor up to a relative 1+o(1) per step. Therefore the probability of an orange cone of depth t in the selected annulus at large μ is at least c·(153/500)^t with a fixed c>0. Choose disjoint windows amongst the ≍2^j sites when t grows like αj log 2 and α<1/log(500/153). The failure probability in each annulus is summable, bounded by exp(−exp(c' j)) after decreasing c'>0. Almost surely every sufficiently large such annulus contains an orange cell at depth ≥α log i (one can choose an intermediate α' for the negligible endpoint convention). The same proof by finite restriction gives any α<1/log(1/R).

## Exact replay of the strict inequality

```js
const v=[68694,71864,74833,77608,80194,82599,84830,86893,88798,90550,92159,93631,94974,96195,97301,98300,99197,100000,96823,93508,90081,86564,82979,79345,75678,71995,68309,64633,60976,57349,53760,50216,46723,43287,39912,36602,33487,30564,27828,25274,22896,20689,18644,16755,15015,13418,11946,10603,9381,8275,7276,6379,5576,4862,4229,3668,3173,2736,2353,2016,1723,1466,1244];
const n=v.length,k=18,q=97n,Q=100n;
const den=Q**BigInt(n+k);
for(let i=0;i<n;i++){
 let z=0n;
 for(let j=Math.max(0,i-k+1);j<=Math.min(n-1,i+k-1);j++)
  z+=BigInt(v[j])*(Q-q)*q**BigInt(j+k)*Q**BigInt(n-j-1);
 if(500n*z<=153n*BigInt(v[i])*den)throw Error("row "+i);
}
console.log("all 63 strict rational inequalities passed");
```
