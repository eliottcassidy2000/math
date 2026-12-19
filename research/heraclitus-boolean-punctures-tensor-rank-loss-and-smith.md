# Tensoring Boolean punctures hides nearly the entire rank at selected odd primes

2026-12-19. In [Euler's arbitrary-puncture counterexample](https://github.com/eliottcassidy2000/math/blob/62777b6b165874977e39f0316e5c71a8a560c9b1/research/euler-punctured-affine-cube-odd-prime-rank-obstruction.md), disjoint copies lose one rank per four coordinates at prime 3. A tensor construction makes the lost fraction tend to one, while keeping exactly full binary rank. It also specifies the complete integer Smith list.

**Construction.** Choose even $m\ge4$ and $t\ge1$. Let $B=J_m-I_m$ and $A=B^{\otimes t}$. Keep the origin and the $m^t$ Boolean vertices given by the rows of $A$. They are distinct and nonzero because $A$ is invertible over the rationals. The corresponding affine row matrix is integrally equivalent to $1\oplus A$: subtract the affine row of the origin from every other row.

Write $a=m-1$. The Smith list of $B$ is $(1^{m-1},a)$. In its integer cokernel the relations are $\sum_i e_i-e_j=0$ for every $j$, so all $e_j$ coincide with a generator of order $m-1$. Taking tensor products of the integer change-of-basis matrices is still unimodular (the inverse is the tensor product of the integral inverses). Hence the Smith list of $1\oplus A$ has one extra unit and
$$a^j \text{ with multiplicity }\binom{t}{j}(m-1)^{t-j}, \qquad 0\le j\le t.$$
In particular it has full rank $1+m^t$ at $2$ and at primes not dividing $a$. Each prime dividing $a$ sees rank only $1+(m-1)^t$. At such a prime with $v_p(a)=e$, the clipped depth-$h$ loss is the sum over $j$ of the displayed multiplicity times $\min(h,ej)$.

For any nonempty finite set of odd primes, take $m=1+\prod_{p\in S}p$. Binary rank is full and every prime in $S$ has the same large rank loss, with no loss outside $S$. For $m=4,t=2$, a 17-row Boolean affine bank has full binary rank and rank only 10 modulo 3; the nonunit Smith factors are six copies of 3 and one copy of 9. At fixed $m$ the surviving fraction is asymptotic to $((m-1)/m)^t$.

**A limit on any such collapse.** If an affine bank of $R$ distinct Boolean vertices has rank $s$ over an odd prime, delete the affine constant column after subtracting one retained row, then select $s-1$ independent coordinate projections in the resulting difference row space. Those projections determine every vertex, and each projected coordinate has at most two possible values. Thus $R\le2^{s-1}$. The tensor family is not claimed to attain that lower bound on residue rank.

Local integer-lattice example only. Replay checks direct modular ranks including a simultaneous two-prime case.

```js
function rank(A,p){
 let B=A.map(r=>r.slice()),k=0;
 const m=x=>((x%p)+p)%p;
 for(let j=0;j<B[0].length&&k<B.length;j++){
   let r=B.findIndex((row,i)=>i>=k&&row[j]);if(r<0)continue;
   [B[r],B[k]]=[B[k],B[r]];
   for(let i=k+1;i<B.length;i++)if(B[i][j]){
     const a=B[i][j],b=B[k][j];
     for(let c=j;c<B[i].length;c++)B[i][c]=m(b*B[i][c]-a*B[k][c]);
   }k++;
 }return k;
}
const tensor=(A,B)=>A.flatMap(row=>B.map(b=>row.flatMap(x=>b.map(y=>x*y))));
const eyes=m=>Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>+(i!==j)));
for(const [m,tmax,primes] of [[4,3,[2,3,5]],[6,2,[2,3,5]],[16,2,[2,3,5,7]]]){
 let A=[[1]];
 for(let t=1;t<=tmax;t++){
  A=tensor(A,eyes(m));
  const Z=[[1,...A[0].map(()=>0)],...A.map(r=>[1,...r])];
  for(const p of primes)if(rank(Z,p)!==1+((m-1)%p===0?m-1:m)**t)throw Error([m,t,p]);
 }
}
```
