# The exact pair-coupling gap for a flat Householder reflection

The pinned [Marcus–de Oliveira conjecture](https://conjectures.io/problems/fulloldproblemscatalog-marcusdeoliveira-conjecture) asks for a convex hull inclusion for the determinant of the sum of two normal matrices. A stronger Merikoski–Virtanen condition seeks one probability law on permutations simultaneously representing every order of squared unitary minors. [Drury](https://www.sciencedirect.com/science/article/pii/S0024379599001731) proved the determinant conjecture for Householder transitions and showed that the stronger condition can fail there in size five. Here is a quantitative version at the first two subset levels.

Let $H=I-\frac2n{\bf1}{\bf1}^{\mathsf T}$ for $n\ge4$. Set $P_k(I,J)=|\det H[I,J]|^2$ and $Q_k(I,J)=\Pr(\sigma(I)=J)$ for $k$-subsets $I,J$. Among all laws matching $P_1$ exactly, the smallest mean row total-variation distance between $Q_2$ and $P_2$ is
\[
 \boxed{\frac{8(n-4)}{n^2(n-1)}}.
\]
The same value is optimal for maximum row distance. In size five it is $2/25$. A sharp law is a uniform single 3-cycle with probability $4/n$ and a uniform single 4-cycle otherwise, with all other points fixed. This measures failure of the stronger condition, not of the determinant conjecture.

## A separating event

For a permutation let $c$ count its moved points and $t$ its 2-cycles. Let $F$ count fixed 2-subsets and $D$ count 2-subsets with disjoint image. Then
\[
 F=\binom{n-c}{2}+t,\quad D=\binom c2-c+t,\quad
 F+D=c^2-(n+1)c+\binom n2+2t .
\]
For the middle formula both chosen points must be moved, and among moved points exactly the $c-t$ unordered adjacent pairs of permutation cycles fail the disjointness test. The quadratic in the last formula is bounded below at integer $c$ by its line through $c=3,4$ (their difference is $(c-3)(c-4)$); $2t$ only increases it. Matching singleton data fixes $\mathbb E c=n(1-(1-2/n)^2)=4-4/n$. The asserted mixture therefore minimizes $\mathbb E(F+D)$. It matches the entire singleton matrix by conjugation invariance.

For $H$, a two-by-two check gives probabilities $(1-4/n)^2,4/n^2,0$ for $J=I$, a one-point exchange, and disjoint $J$ respectively. Put $x=1-4/n$. In the minimizing mixture the expected disjoint count is $2x$ and the expected fixed count is
\[
 \binom{n-4}{2}+\frac4n(n-4)=\binom n2(1-4/n)^2+2x.
\]
The event “fixed or disjoint” therefore gives an excess of at least $4x$ after summing the probabilities over all rows, for **every** law matching singletons. Divide by $\binom n2$ for the TV lower bound. In the mixture conjugation symmetry makes each row identical by intersection size: both the fixed and disjoint classes have nonnegative excess, and the remaining class has the compensating deficit. That gives equality for every row, proving both optima.

This supplies a boundary for the [marked tournament minor dictionary](./nemenyi_tournament_matrix_pfaffian_walsh_dictionary_20261212.md): recovering all subset-indexed minor data does not permit one common positive permutation averaging law across all levels.

## Exact replay

This checks sizes 4 through 8 by enumerating all permutations, counting literal subset transports and testing the optimal mixture with integer denominators.

```js
function* perms(A){
 if(!A.length){yield [];return}
 for(let i=0;i<A.length;i++)for(const p of perms(A.filter((_,j)=>i!==j)))
  yield [A[i],...p];
}
const C2=n=>n*(n-1)/2;
const assert=(x,...m)=>{if(!x)throw Error(m)};
for(let n=4;n<=8;n++){
 const A=Array.from({length:n},(_,i)=>i);
 const P=A.flatMap(i=>A.filter(j=>j>i).map(j=>[i,j]));
 const mask=([i,j])=>(1<<i)|(1<<j);
 const M=P.map(mask),where=new Map(M.map((x,i)=>[x,i]));
 const table=()=>P.map(()=>P.map(()=>0));
 const T3=table(),T4=table(),Q3=A.map(()=>A.map(()=>0)),Q4=A.map(()=>A.map(()=>0));
 let a=0,b=0;
 for(const p of perms(A)){
  const c=A.filter(i=>p[i]!==i).length,t=A.filter(i=>p[i]>i&&p[p[i]]===i).length;
  const dest=P.map(([i,j])=>mask([p[i],p[j]]));
  const f=dest.filter((x,j)=>x===M[j]).length,d=dest.filter((x,j)=>(x&M[j])===0).length;
  assert(f===C2(n-c)+t&&d===C2(c)-c+t,n,c,t,f,d);
  assert(f+d>=(6-n)*c+C2(n)-12,n,c);
  if(c===3||(c===4&&t===0)){
   const T=c===3?T3:T4,Q=c===3?Q3:Q4;
   if(c===3)a++;else b++;
   A.forEach(i=>Q[i][p[i]]++);
   dest.forEach((j,i)=>T[i][where.get(j)]++);
  }
 }
 for(const i of A)for(const j of A)
  assert(n*(4*b*Q3[i][j]+(n-4)*a*Q4[i][j])===a*b*(i===j?(n-2)**2:4),n,i,j);
 for(let i=0;i<P.length;i++){
  let excess=0;
  for(let j=0;j<P.length;j++){
   const intersects=M[i]&M[j];
   const diff=n*(4*b*T3[i][j]+(n-4)*a*T4[i][j])-
      a*b*(i===j?(n-4)**2:intersects?4:0);
   assert(i===j||!intersects?diff>=0:diff<=0,n,i,j,diff);
   excess+=Math.max(0,diff);
  }
  assert(excess*C2(n)===4*n*(n-4)*a*b,n,i,excess,a,b);
 }
}
```
