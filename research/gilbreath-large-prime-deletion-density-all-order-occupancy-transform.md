# An exact occupancy transform for sparse Gilbreath wheel densities

The [five-prime calculation](https://github.com/eliottcassidy2000/math/blob/fd6345fc72c43249d82b7a6b80e43b756c7046b8/research/gilbreath-five-large-primes-exact-fold39-density-and-histogram.md) explicitly counts the collision where five primes hit four old-wheel sites. There is an all-order transform that includes every such collision automatically. All that the folded row must supply is a census by number of *distinct deleted sites*.

Fix an old-wheel phase and a window with L positive slots after an anchor conditioned to survive. Assume every added prime can hit at most one slot including the anchor, and their residue choices are independent by CRT. Put t_q=1/(q−1). Given an anchor survivor, each of the L positive slots is hit with probability t_q by prime q, and the prime is idle in the window with probability 1−L t_q. For a specified output value, let f(A) be its indicator when exactly the slots A are deleted. Take L large enough that the required folded output is determined for every admissible deletion set.

On functions of A define E_s f(A)=f(A∪{s}) and D=Σ_s(E_s−I). These operators commute and E_s²=E_s. Then, exactly,
`Pr(value)= (∏_q (I+t_q D) f)(∅)=Σ_j e_j(t) (D^j f)(∅)`.
This is already the desired collision correction. The exponential generating function of the coefficients is
`Σ_j (D^j f)(∅) z^j/j! = exp(−Lz) Σ_A f(A) (exp(z)−1)^|A|`.
Indeed exp(zE_s)=I+(exp(z)−1)E_s. Equivalently, if N_k counts the good masks of size k across W equally probable old phases, the coefficient of e_j is
`(1/W) Σ_(k≤j) N_k k! Σ_(k≤ℓ≤j) binom(j,ℓ)(−L)^(j−ℓ) S(ℓ,k)`,
where S(ℓ,k) is the Stirling number of the second kind. The factor k!S(ℓ,k) counts assignments onto k occupied slots, not all k-subsets again. The unused choices contribute the remaining alternating signs.

One can also diagonalize: the test that *all* sites in a set C survive is an eigenfunction of D with eigenvalue −|C|. Thus a Möbius expansion of f in these survival tests gives an equivalent exact linear combination of products ∏_q(1−|C|t_q). Neither form assumes the folds are linear; all nonlinearity is in the mask census f. Independence is between prime allocations, not between deleted slots.

## Fold 39 on the 7# wheel: sixth-order reduction

For six extra primes q≥103, there are L=46 positive slots. The maximum span across 46 gaps of 7# is 204, so the one-hit law is exact. Below four deletions no nonbinary value occurs. The existing four-mask and five-mask censuses give the following N₄ and N₅ after allowing slot 46 as an extra unused slot:

| value | N₄ | N₅ | sixth coefficient |
|---|---:|---:|---:|
| 4 | 4 | 168 | 15N₆(4)−51530 |
| 6 | 0 | 68 | 15N₆(6)−44370 |
| 8 | 0 | 12 | 15N₆(8)−7830 |
| 10 | 0 | 2 | 15N₆(10)−1305 |
| Any nonbinary | 4 | 250 | **15N₆−105035** |

For N₅, the extra slot adds four value-4 masks and no others. The same formula covers any new value with N₄=N₅=0. The fourth and fifth all-bad coefficients reproduce 2 and 185. The only additional enumeration needed for sixth order is the census of sets of six distinct deleted slots. The factors 15 and 105035 are exact, but this note does not claim an N₆ value. For a larger bank with the same one-hit condition on the L=46 window, the expansion through sixth order has an O(e₇) remainder: when at most six primes hit, that window determines the output, and the seven-hit event has probability at most 46⁷e₇. The same finite-order expansion of the idle factors gives the remaining Bonferroni errors.

The one-hit hypothesis is explicit: this sixth-order specialization does not automatically cover q=101, nor does it apply to actual primes used as the surviving sequence with no finite-wheel anchor. The archive perspective is the same as [the missing four-face](https://github.com/eliottcassidy2000/math/blob/5e39953fcc8628a368074c37df1f944563997d38/research/gilbreath-337-wheel-exact-four-dimensional-missing-face.md) (a mask is not an allocation) and the [two-hull OR pools](https://github.com/eliottcassidy2000/math/blob/abf2780969af4fa4a9d8a209c5f3a0dcf343ab7c/research/gilbreath-two-hull-pooling-sharp-no-repeat-report-cost.md) (coincident inputs combine by union).

```js
const fact=n=>{let p=1n;for(let j=2;j<=n;j++)p*=BigInt(j);return p;};
const choose=(n,k)=>fact(n)/(fact(k)*fact(n-k));
const S=Array.from({length:7},()=>Array(7).fill(0n));S[0][0]=1n;
for(let j=1;j<=6;j++)for(let k=1;k<=j;k++)S[j][k]=S[j-1][k-1]+BigInt(k)*S[j-1][k];
function c(j,N,L=46){let z=0n;for(let k=0;k<=j;k++)for(let l=k;l<=j;l++)
 z+=BigInt(N[k]??0)*fact(k)*choose(j,l)*BigInt(-L)**BigInt(j-l)*S[l][k];
 if(z%48n)throw Error('normalization');return z/48n;}
const N=[0,0,0,0,4,250,0];
if([c(4,N),c(5,N),c(6,N)].join()!=='2,185,-105035')throw Error('coefficients');
for(const [a,b,w] of [[4,168,-51530],[0,68,-44370],[0,12,-7830],[0,2,-1305]])
 if(c(6,[0,0,0,0,a,b,0])!==BigInt(w))throw Error('histogram');
```
