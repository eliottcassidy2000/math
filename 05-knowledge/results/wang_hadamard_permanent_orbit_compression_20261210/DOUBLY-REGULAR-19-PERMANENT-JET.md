# Two identical Gram boards split at the twelfth permanent coefficient

Gauss’s [two order-19 doubly regular tournament boards](https://github.com/eliottcassidy2000/math/blob/50bc9cb5df97fc43c602a225c92cb7a9df6b2ada/05-knowledge/results/tournament_labeled_gram_collision_doubly_regular_20261210.md) give a new distinction for the Wang track. Their skew Hadamard completions **agree in permanent** but not in the diagonal-weighted permanent. The first difference occurs at twelve moved vertices, and it gives a nonzero first derivative at the actual Hadamard point.

For either row S from [McKay’s order-19 catalogue](https://users.cecs.anu.edu.au/~bdm/data/drtourn19.txt), let K be the skew order-20 completion with top-left block S, last column −1 and last row +1 off the diagonal. The exact same labeled Gram identity holds for both completions:

    KK^T=19I.

It follows from S1=0 and SS^T=19I−J, also verified directly below. The Hadamard I+K has permanent +219414528 for each. Negating its nineteen finite rows gives the usual all-positive border normalization and changes the sign to −219414528.

Let P_i(t)=per(t I+K_i). Exact coefficient extraction gives, with u=t²,

    P₂(t)−P₁(t) = 2949120 (u−1)(u³+21u²+27u−17).

In particular the first differing coefficient of per(I+zK) is at degree 12, because the displayed polynomial has degree 8 in t and per(I+zK)=z²⁰ P(1/z). The derivative difference P₂′(1)−P₁′(1) is 188743680. Thus the quadratic labeled board does not determine the full permanent response, even though this pair does **not** give unequal permanent values at the Hadamard point.

## Why computing only the finite part misses the equality

Write L=I+S. In the all-positive border normalization, expansion at the infinity row and column gives per(H)=−per(L)+Σ_(i,j) per(L with row i and column j deleted). The minus sign in the fixed-infinity term comes from the nineteen negative finite rows. The removed-minor term instead has eighteen such rows.

The two finite permanents are −983040 and 8454144; the sum of all the removed-row/column permanents is respectively −220397568 and −210960384. The changes cancel exactly at t=1. This separates the finite fixed-infinity term from the genuine boundary term; neither equality of Gram nor a single fixed stratum explains their cancellation. It is not asserted that every order-19 core or other same-Gram pair must show such a cancellation.

## Exact replay

The coefficient DP retains the column subset and the diagonal degree. To guard exactness, after each subset assert that every stored coefficient has magnitude below 2^48. Then a later update consisting of at most twenty signed terms cannot make even an intermediate sum reach 2^53. Direct scalar subset DP independently matched t=0,1,2,3, as well as the finite part at t=1.

```js
const rows = [
  "111111111000000000111100001111100000110110011000111100011000111110110111010110011101010110011010110001011000011011011110101100101010110000111011001010100110001011000011101",
  "111111111000000000111100001111100001101010010010111110101001011101110111011000110111010111010100110001011101001011011011101100101010110010011100100110100101110011000011101"
];
function P(row) {
  const n=20, d=n+1, N=1<<n;
  const K=Array.from({length:n},()=>new Int8Array(n)); let h=0;
  for(let i=0;i<n-1;i++) for(let j=i+1;j<n-1;j++)
    K[j][i]=-(K[i][j]=row[h++]==="1"?1:-1);
  for(let i=0;i<n-1;i++){K[n-1][i]=1;K[i][n-1]=-1;}
  for(let i=0;i<n;i++) for(let j=0;j<n;j++)
    if(K[i].reduce((s,v,k)=>s+v*K[j][k],0)!==(i===j?19:0))throw Error("Gram");
  const F=new Float64Array(d*N),p=new Uint8Array(N); F[0]=1;
  for(let m=1;m<N;m++){
    const i=(p[m]=1+p[m&(m-1)])-1,a=m*d;
    for(let w=m;w;w&=w-1){
      const b=w&-w,j=31-Math.clz32(b),c=(m^b)*d;
      if(i===j){for(let k=0;k<=i;k++)F[a+k+1]+=F[c+k];}
      else for(let k=0;k<=i;k++)F[a+k]+=K[i][j]*F[c+k];
    }
    for(let k=0;k<=i+1;k++)if(Math.abs(F[a+k])>=2**48)throw Error("precision");
  }
  return [...F.slice(-d)];
}
const [a,b]=rows.map(P),delta=b.map((x,i)=>x-a[i]);
const expected=[50135040,0,-129761280,0,17694720,0,58982400,0,2949120];
if(delta.some((x,i)=>x!==(expected[i]??0))) throw Error("difference");
if(a.reduce((x,y)=>x+y)!==219414528||b.reduce((x,y)=>x+y)!==219414528)throw Error("Hadamard value");
console.log(delta);
```
