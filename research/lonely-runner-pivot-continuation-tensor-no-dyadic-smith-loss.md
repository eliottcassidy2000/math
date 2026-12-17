# The pivot continuation tensor loses no dyadic Smith digits

The [degree-two continuation theorem](https://github.com/eliottcassidy2000/math/blob/a4fdb29efd0b2421d88d2d59b00bb2d3e6e6a9fb/research/lonely-runner-dyadic-phase-tensor-exact-continuation-rank.md) recovers an arbitrary rational phase state from the quarter-band guard indicators and pair tests using one fixed pivot. There is an integral strengthening:

**Theorem.** For N=2^h≥16, on the n=N/4 classes of odd phases modulo sign, there are exactly n permitted continuation count tests that determine an arbitrary phase state modulo 2^s for every s≥1, with **no precision loss**. Use the empty count, the pivot guard, and, for each nonpivot representative of an involution pair, its singleton count and its joint count with the pivot. This number of linear tests is necessary even modulo 2. The same explicit bank need not be saturated at odd primes: at N=64 its only nonunit Smith factors are 17,17.

## Negacyclic sign block

Write m=n/2, let g=5 generate the phase class group, and let c=g^m be its involution. Let f=2A_1−1 be the sign of the middle-half membership. Then f(cr)=−f(r). Choose one phase and one guard from each c-pair. The m by m sign block consists of f(ur) at those row and column marks. Changing representatives flips the corresponding rows or columns; changing the cyclic ordering only permutes them. Thus its determinant agrees in absolute value with that of F(J), where

    F(X)=sum_{i=0}^{m−1} f(g^i)X^i,
    J is the signed shift with J^m=−I.

Indeed in the power-basis multiplication table modulo X^m+1, changing a column index to its negative, with its resulting sign, turns the difference-index convolution into the displayed sum-index sign block.

Write F(X)=1+X+...+X^(m−1)+2Q(X) for an integer polynomial Q. Then

    (I−J)F(J)=2[I+(I−J)Q(J)].

Modulo 2, I−J is nilpotent since m is a power of two and J^m=I modulo two. It commutes with Q(J), so the expression in brackets is a unit modulo two. Since det(I−J)=2, the sign determinant has valuation exactly m−1. The sign block modulo two is the all-ones matrix. These two facts give its local Smith valuations exactly: one zero and m−1 ones.

## Turn the sign loss into actual allowed reads, without division

Choose the phase representatives from the half where the pivot is safe, so the pivot sign row is all +1. Write D for the count matrix on that half using its total and its m−1 nonpivot singleton tests. Replacing its nonpivot rows by twice the row minus the total gives the sign block. Thus det(D) is the sign determinant divided by 2^(m−1), which is *odd*, even though the underlying sign matrix itself loses a digit. This argument uses an integral observation bank; the decoder never divides a noisy count by two.

The full observations split integrally into two copies of D. The pivot count is the first-half total and subtracting it from the empty count gives the other total. Likewise the joint count is the first-half guarded count, and subtracting it from the singleton gives the other-half count. On that half the guarded tests are complements of the first-half tests under the named involution c; subtracting their rows from the total changes them back to D. All operations separating the bank are unimodular. So its Smith factors are exactly those of D, each repeated twice. Over Z/2^s the two matrices are invertible for every s. Over F_2 fewer than n linear scalar observations cannot distinguish arbitrary n-bit states, giving optimality. This result does not assert that a restricted set of actual reachable phase masks has the same information lower bound.

## Small determinant check

The signed determinants of D for N=16,32,64,128,256 in the ordering below are −1,1,17,21121,29102880226241. In particular the nonunit factors at N=64 are two copies of 17, in agreement with the odd-prime rank defect of the single-guard table but obtained here for the full continuation bank.

```js
function det(A){
  A=A.map(r=>r.map(BigInt));let d=1n,s=1n;
  for(let k=0;k+1<A.length;k++){
    let i=k;while(i<A.length&&!A[i][k])i++;if(i===A.length)return 0n;
    if(i!==k){[A[i],A[k]]=[A[k],A[i]];s=-s;}
    const p=A[k][k];
    for(let i=k+1;i<A.length;i++)for(let j=k+1;j<A.length;j++)
      A[i][j]=(p*A[i][j]-A[i][k]*A[k][j])/d;
    for(let i=k+1;i<A.length;i++)A[i][k]=0n;
    d=p;
  }return s*A.at(-1).at(-1);
}
const checks=[];
for(let N=16;N<=256;N*=2){
  const m=N/8,p=[1];
  for(let i=1;i<m;i++)p.push(p.at(-1)*5%N);
  const A=(u,r)=>{const z=u*r%N;return z>N/4&&z<3*N/4?1:0;};
  const U=Array.from({length:N/4},(_,i)=>2*i+1);
  const one=U.filter(r=>A(1,r));
  checks.push(String(det([one.map(()=>1),...p.slice(1).map(u=>one.map(r=>A(u,r)))])));
}
if(checks.join()!=="-1,1,17,21121,29102880226241")throw Error("determinant replay");
```

The result prices information lost by observation on one named grid. It neither removes the higher-order marginal obstruction for a fixed guard bank nor supplies a recursion across unbounded denominators.
