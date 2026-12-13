# A 13-vertex prime endpoint for the two-Paley sevenfold pair

The [session 197 two-orbit witness](https://github.com/eliottcassidy2000/math/blob/f16281faad9c430dd66f9fc121fedc9c39c9dfd8/session197/orbit-wildcard/PROOF.md#6-two-synchronized-paley-orbits-give-a-module-indecomposable-7p-graph) and [Shannon's seam classification](https://github.com/eliottcassidy2000/math/commit/7889ead11ebc83122cfa9fc4c3d4f495bf1d4b07) supply the upper endpoint (7p=15,144,269). The lower endpoint (p=2,163,467) is also a tournament Hamiltonian-path count. Here is an exact 13-vertex witness, with vertex indices starting at zero and bit j in row i specifying i→j.

```
[5768,2533,7537,7190,3651,2009,1289,2396,1561,206,4738,5985,1010]
```

The Hamilton path counts by final vertex in the same order are

```
[205739,121681,113284,142738,164736,130134,260644,147494,212412,177136,221598,135020,130851]
```

They sum to 2,163,467. Trial division through 1470 proves this is prime (1470²≤p<1471²). The tournament has no nonidentity automorphism: an automorphism acts freely on Hamilton paths regarded as ordered words, so its group order divides p, and it also divides 13!, which has no prime divisor greater than 13. This is therefore a concrete pair from an asymmetric 13-vertex board to the order-seven-symmetric 14-vertex board. It is not an operation on paths, not a spectrum gap result, and not a proof for arbitrary primes.

## How to search all apex choices without restarting the count

For a fixed n-vertex core, write (E_i(S)) for the count of spanning paths on S ending at i and (B_j(S)) for the analogous count beginning at j. Let x_i indicate that the added apex beats i, and put (K_{ij}=\sum_{S\ni i,\,S\not\ni j}E_i(S)B_j(V\setminus S)). Cutting a path at the apex gives
[
H(x)=\sum_i (1-x_i)E_i(V)+\sum_i x_iB_i(V)+\sum_{i,j}(1-x_i)x_jK_{ij}.
]
The first two summands are the two end positions. A Gray walk through the (2^n) apex choices changes one bit at a time; keeping the first difference in each bit gives O(n) updates per step after K is computed. This found the witness, but direct verification below does not depend on the search.

```js
const out = [5768,2533,7537,7190,3651,2009,1289,2396,1561,206,4738,5985,1010];
const n = out.length, all = (1<<n)-1;
for(let i=0;i<n;i++){
  if((out[i]>>i)&1) throw Error("loop");
  for(let j=i+1;j<n;j++)
    if(((out[i]>>j)&1)+((out[j]>>i)&1)!==1) throw Error("not a tournament");
}
const dp=Array.from({length:all+1},()=>new Int32Array(n));
for(let j=0;j<n;j++) dp[1<<j][j]=1;
for(let s=1;s<=all;s++) for(let j=0;j<n;j++){
  const t=s^(1<<j);
  if(!((s>>j)&1)||!t)continue;
  for(let i=0;i<n;i++) if(((t>>i)&1)&&((out[i]>>j)&1)) dp[s][j]+=dp[t][i];
}
const p=dp[all].reduce((a,b)=>a+b,0);
if(p!==2163467||JSON.stringify([...dp[all]])!==JSON.stringify([205739,121681,113284,142738,164736,130134,260644,147494,212412,177136,221598,135020,130851])) throw Error("wrong count");
for(let d=2;d*d<=p;d++) if(p%d===0) throw Error("not prime");
```

## Archive draws

- [Fivefold boundary guards](https://github.com/eliottcassidy2000/math/blob/f16281faad9c430dd66f9fc121fedc9c39c9dfd8/05-knowledge/results/fivefold_boundary_20261018g.md): retain the comparison coordinate when passing between two representations, rather than relying on a shared numeral.
- [Square-sum prime ports](https://github.com/eliottcassidy2000/math/blob/f16281faad9c430dd66f9fc121fedc9c39c9dfd8/05-knowledge/results/squaresum_prime_ports_ferrers_65_20261209.md): distinguish restoring a full boundary calculation from recognizing a factor pair; here (K_{ij}) supplies the actual path-boundary data.
- [Golay equivariant lifts](https://github.com/eliottcassidy2000/math/blob/f16281faad9c430dd66f9fc121fedc9c39c9dfd8/05-knowledge/results/lagrange_golay_equivariant_maximal_partial_lifts_20261211.md): the existence of a model and the existence of a symmetric model are different constraints. This prime endpoint cannot have forced nontrivial symmetry.
