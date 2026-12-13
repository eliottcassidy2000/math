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

## All five archived two-rotation prime cofactors now have compact lower endpoints

The [mixed-seam archive](https://github.com/eliottcassidy2000/math/blob/f16281faad9c430dd66f9fc121fedc9c39c9dfd8/05-knowledge/results/paley21_quintic_ports_20261203/paley_orbits.cpp) classifies the prime cofactors from two seven-vertex circulant blocks with a translation-invariant cross seam. The [original upper-endpoint masks](https://github.com/eliottcassidy2000/math/blob/f16281faad9c430dd66f9fc121fedc9c39c9dfd8/05-knowledge/results/chanpak_waves_20261113/scripts/w59_receipts.txt) are credited below. No circulation hypothesis is imposed on the prime endpoint. [Gauss's separate transitive-spine witnesses](https://github.com/eliottcassidy2000/math/commit/2fb00f496c6ef7b59333462a6ddcd5303b709d3b) also give two of the primes by a different construction.

| p | H on the upper endpoint | Order of the p witness | Rotating block masks (left, right, cross) |
|---:|---:|---:|:---|
| 2,158,693 | 15,110,851 | 13 | 14, 42, 3 |
| 2,163,467 | 15,144,269 | 13 | 22, 22, 3 |
| 3,513,421 | 24,593,947 | 14 | 14, 104, 7 |
| 3,520,009 | 24,640,063 | 14 | 14, 22, 19 |
| 3,550,843 | 24,855,901 | 13 | 14, 14, 7 |

The prime witnesses can be independently checked together with all upper witnesses by the following replay. For a triple of rotating masks bit d reads the difference j−i mod 7; the first two masks specify both internal arcs, and the last specifies left→right rather than right→left. The five upper boards have full automorphism group C7, because the simultaneous rotation is present and the prime cofactor is >14. All five lower boards have trivial automorphism groups by the same free-action argument. Thus this closes the finite cofactor list for the *two-rotation family*, not the general prime spectrum.

```js
const data = [{"p":2158693,"A":[5214,3980,7984,4276,6306,3587,5182,2149,4857,6361,5016,5449,162],"t":[14,42,3]},{"p":2163467,"A":[5768,2533,7537,7190,3651,2009,1289,2396,1561,206,4738,5985,1010],"t":[22,22,3]},{"p":3513421,"A":[7924,3837,16240,8181,4576,15680,8064,1572,12931,11312,2320,8592,11906,1243],"t":[14,104,7]},{"p":3520009,"A":[5662,14332,3768,8112,7488,7697,16045,7729,13541,3344,14336,4355,516,6845],"t":[14,22,19]},{"p":3550843,"A":[5794,2860,4465,7941,1195,6856,2203,1294,4721,3284,4454,1429,2770],"t":[14,14,7]}];
function check(A) {
  const n=A.length, Q=1<<n, f=new Int32Array(Q*n);
  for(let i=0;i<n;i++){
    if((A[i]>>i)&1)throw Error("loop");
    for(let j=i+1;j<n;j++)if(((A[i]>>j)&1)+((A[j]>>i)&1)!==1)throw Error("not a tournament");
  }
  for(let s=1;s<Q;s++)for(let w=s;w;w&=w-1){
    const b=w&-w,i=31-Math.clz32(b),t=s^b;
    let v=t?0:1;
    for(let k=t&A[i];k;k&=k-1)v+=f[t*n+31-Math.clz32(k&-k)];
    f[s*n+i]=v;
  }
  return f.slice((Q-1)*n).reduce((a,b)=>a+b,0);
}
function pair([l,r,s]) {
  const A=Array(14).fill(0);
  for(let i=0;i<7;i++)for(let j=0;j<7;j++){
    const d=(j-i+7)%7;
    if((l>>d)&1)A[i]|=1<<j;
    if((r>>d)&1)A[7+i]|=1<<(7+j);
    if((s>>d)&1)A[i]|=1<<(7+j);else A[7+j]|=1<<i;
  }
  return A;
}
for(const {p,A,t} of data){
  if(check(A)!==p||check(pair(t))!==7*p)throw Error("path count");
  for(let d=2;d*d<=p;d++)if(p%d===0)throw Error("not prime");
}
```
