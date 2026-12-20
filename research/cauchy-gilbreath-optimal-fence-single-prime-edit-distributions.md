# The two permutation charts have exact named-prime edit-count laws

[Euler's large-edit inventory](https://github.com/eliottcassidy2000/math/blob/6568c50c61d9da46db22d4d8c01a2d6b4b9590c4/research/euler-gilbreath-minimum-fence-high-edit-inventory-law.md) records which primes are edited on joins of weight above two. Here is an exact **within-chart** law for the two largest weight-two factors of the [uniform optimal spanning tree](https://github.com/eliottcassidy2000/math/blob/fefad9ee11bf2bc8f1390f56d278574f3f95af43/research/gilbreath-minimum-fence-spanning-tree-count-and-seam-law.md). The random variable counts selected edges that change a fixed prime, not the total number of changed coordinates.

Let PGF mean the polynomial E[t^X]. Then the two laws are
```
full 24-chart, any prime:
t^3 ((1+t)/2)^5 ((3+t)/4)^9 ((3+5t)/8)^6.

restricted 18-chart, prime 67:
t^2 ((1+t)/2)^4 ((3+t)/4)^4 ((3+2t)/5) ((3+4t)/7)^2 ((6+t)/7)^2.
```
The full chart guarantees three edits of each fixed prime, and the restricted chart guarantees two for 67. In each case the *marginal count* can be represented as that deterministic number plus independent Bernoulli variables with the displayed probabilities. This is not independence of the edits on named edges, nor independence of counts across different primes. The supports are respectively 3 through 23 and 2 through 15.

## Exact certificate

Use the [permutation census](https://github.com/eliottcassidy2000/math/blob/3d1cf9dc5681911e5f2c82d95ca2fe9c62d70e21/research/gilbreath-span-200-optimal-fence-census-and-permutation-components.md): vertices are bijections between the four primes and slots. A valid edge exchanges two assignments. In the restricted chart label prime 67 as 0 and label its forbidden slot 66 as 0; omit every permutation with first entry zero.

Give each edge involving the named prime weight t, and all other edges weight 1. The weighted matrix-tree theorem makes the reduced Laplacian determinant the exact generating polynomial of tree counts. Divide by its value at 1. The determinant has degree at most n−1 on n vertices since every tree has n−1 edges. So evaluating the integer formula at the n points 0,...,n−1 certifies its coefficients, not just the means. The expressions before normalization are:
```
10368 t^3 (1+t)^5 (3+t)^9 (3+5t)^6,
729 t^2 (1+t)^4 (3+t)^4 (3+2t) (3+4t)^2 (6+t)^2.
```

```js
const perm=a=>a.length?a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(b=>[x,...b])):[[]];
function det(a){let b=1n;for(let k=0;k+1<a.length;k++){const v=a[k][k];if(v===0n)return 0n;for(let i=k+1;i<a.length;i++)for(let j=k+1;j<a.length;j++)a[i][j]=(a[i][j]*v-a[i][k]*a[k][j])/b;b=v;}return a.at(-1).at(-1);}
function graph(restrict){
 const Q=perm([0,1,2,3]).filter(x=>!restrict||x[0]!==0);
 const E=[];for(let i=0;i<Q.length;i++)for(let j=i+1;j<Q.length;j++){
  const S=[0,1,2,3].filter(k=>Q[i][k]!==Q[j][k]);if(S.length===2)E.push([i,j,S]);
 }
 return [Q,E];
}
function tau(Q,E,b,t){
 const n=Q.length,L=Array.from({length:n},()=>Array(n).fill(0n));
 for(const [i,j,S] of E){let w=S.includes(b)?BigInt(t):1n;L[i][i]+=w;L[j][j]+=w;L[i][j]-=w;L[j][i]-=w;}
 return det(L.slice(0,-1).map(x=>x.slice(0,-1)));
}

for(const restricted of [false,true]){
 const [Q,E]=graph(restricted);
 for(let T=0;T<Q.length;T++){
  const t=BigInt(T);
  const v=restricted?
    729n*t**2n*(1n+t)**4n*(3n+t)**4n*(3n+2n*t)*(3n+4n*t)**2n*(6n+t)**2n:
    10368n*t**3n*(1n+t)**5n*(3n+t)**9n*(3n+5n*t)**6n;
  if(tau(Q,E,0,T)!==v)throw Error([restricted,T]);
 }
}
```

The minimum exponents can also be seen directly: freeze the marked prime. This leaves four components of six permutations in the full chart and three in the restricted one. Any spanning tree needs at least one fewer marked edge than the number of components to join them. The factors above extend that lower bound to the full count distribution. These are edit histories of CRT fences; no prime adjacency is implied.
