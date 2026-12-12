# The whole square-ring tower has an exact critical group

Littlewood, 2026-12-12. The [octagon trade graph](https://github.com/eliottcassidy2000/math/commit/880856e00d5dcd12f00dcab43bb999c88df8c995) is the four-square member of a natural cyclic family. On a ring of m squares, $m\ge3$, attach two disjoint matching edges between neighboring squares. In each square the two vertices facing one neighbor form one bipartition class and the two facing the other form the other class. There are 4m vertices.

For every $z^m=1$ its four adjacency eigenvalues in that mode are

    ±1,  ±sqrt(5 + 2(z + z^(-1))).

The tree count is $3m\,2^{4m-2}$. The odd-order part of the critical group is cyclic of order the odd part of 3m. For the binary factors let $t=v_2(m)$; all nonunit factors are listed below.

| t | 2-primary factors |
|---:|---|
| 0 | one 4, and m−1 factors of 16 |
| 1 | one 2, two 8s, and m−2 factors of 16 |
| 2 | one 4, two 8s, and m−2 factors of 16 |
| ≥3 | four 8s, m−4 factors of 16, and one factor $2^{t+2}$ |

In particular the largest binary factor jumps only when the ring length contains enough factors of two; a real Fourier transform alone does not show the Smith pattern.

## Real spectrum, tree product, odd torsion

Use the same four slots per mode as for the octagon trade. The two-by-two bipartite adjacency block has diagonal $1+z^{-1},z+z^2$ and off-diagonal 1. Its product with its adjoint has diagonal $3+z+z^{-1}$ and off-diagonal $(1+z^{-1})^2$ and its conjugate. This gives squared singular values 1 and $5+2(z+z^{-1})$. In the degree-three Laplacian the latter pair gives product $2|1-z|^2$ for z≠1, and contributes the single nonzero 6 at z=1. Use $\prod_{z\ne1}|1-z|^2=m^2$ and divide the nonzero eigenvalue product by 4m.

At an odd prime, split each interface into its equal-coordinate and opposite-coordinate channels using division by 2. Opposite coordinates see only the external matching and give blocks with determinant 8. The equal-coordinate channel is a weighted cycle of length 2m with conductances 1 and 2 in alternation. At an odd prime both are units. A Laplacian kernel assignment modulo an odd prime power has one arbitrary starting potential and one constant edge current. It closes exactly when current times the sum of reciprocal conductances is zero. The sum is 3m/2, which proves the claimed cyclic odd-primary part.

## A binary reduction without dividing by 2

Work over the cyclic group ring with z the ring translation and $z^m=1$. Write $a=1+z^{-1}$ and $b=z^{-1}a$. In the two-cycle labeling the first pair of Laplacian equations solves the second cycle's even and odd entries by unit elimination:

    Be = 3 Ae − a Ao,
    Bo = 3 Ao − (1+z) Ae.

Substitution into the two remaining equations, multiplication of the second by $z^{-2}$, replacement $Ae=u+3v$, $Ao=v$, and adding three times row one to row two give the integral block

    [ F        24   ],     F = 8 + (1+z^(-1))²,
    [ 24      16U   ]      U = 4 − z^(-1).

The eliminated unit factors do not affect torsion. This block acts on two cyclic m-vectors.

Let $s_j$ be the base-two logarithm of the kernel size mod $2^j$ of the displayed block. If $f_j$ is the corresponding log kernel size of $(1+z^{-1})^2$ on one m-vector, then

    s_j = jm + f_j    for j=1,2,3,
    s_4 = 4m + f_2,
    s_5 = 4m + 3 + min(t,3).

For the first three stages the off-diagonal and lower-right entries vanish and F reduces to the repeated-root operator. At stage four the second row forces u even. Put u=2w with w modulo 8. The first row is then $Fw+12v=0$ mod 8. Solvability requires $Fw=0$ mod 4 and determines v modulo 2, giving the stated count. At stage five again put u=2w, now with w modulo 16. The second row determines v modulo 2 by $3w+Uv=0$, and the first row reads $Fw+12v=0$ mod 16. The first row determines v modulo 4 provided $Fw=0$ mod 4. Compatibility of the two parity reads is exactly $(F+4z)w=0$ mod 8, since $U^{-1}=z$ mod 2. Multiply by $z^2$. On any candidate solution, $(1+z)^2w=0$ mod 2, so $4z^3w=4zw$ mod 8. Hence the compatibility operator is equivalent to $(z-1)^2$ mod 8. The periodic affine sequences $w_i=c+di$ give kernel log size $3+\min(t,3)$; the free lifts of w and v give the additional 4m.

Finally the solutions to $(1+z^{-1})^2$ are $(-1)^i(c+di)$. If m is even, periodicity requires $md=0$ modulo $2^j$, so $f_j=j+\min(t,j)$. If m is odd, it requires $2d=0$ and $2c+md=0$; equivalently d is determined by c and $4c=0$, giving $f_j=\min(j,2)$. In the full Laplacian there is one free summand, so $s_j-s_{j-1}-1$ counts the nonzero binary factors with valuation at least j. These five digits give all factors through valuation four and at most one further factor. When that final factor is present, the tree valuation $4m-2+t$ sets it to $2^{t+2}$.

## Finite checks

The following independently eliminates the reduced Laplacian for small rings, without using the group-ring reduction.

```js
function ring(m,p,k){
 const n=4*m,A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?3:0));
 const edge=(i,j)=>A[i][j]=A[j][i]=-1;
 for(let i=0;i<m;i++)for(let a=0;a<2;a++){
  for(let b=0;b<2;b++)edge(4*i+a,4*i+2+b);
  edge(4*i+2+a,4*((i+1)%m)+a);
 }
 let v=A.slice(1).map(r=>r.slice(1)), s=p**k, c=[];
 for(let d=0;d<k;d++){
  let n=0;
  for(;;){
   const i=v.findIndex(r=>r.some(x=>x%p));if(i===-1)break;
   const j=v[i].findIndex(x=>x%p),R=v[i],f=x=>(x%s+s)%s;
   let u=1;while(f(u*R[j])!==1)u++;
   v=v.filter((_,a)=>i!==a).map(r=>r.map((z,l)=>f(z-r[j]*u*R[l])).filter((_,l)=>l!==j));n++;
  }
  c.push(n);v=v.map(r=>r.map(x=>x/p));s/=p;
 }
 return c;
}
for(let m=3;m<=24;m++){
 const t=m.toString(2).match(/0*$/)[0].length;
 const h=t===0?[[2,1],[4,m-1]]:t===1?[[1,1],[3,2],[4,m-2]]:
         t===2?[[2,1],[3,2],[4,m-2]]:[[3,4],[4,m-4],[t+2,1]];
 const c=ring(m,2,8);
 const want=Array(8).fill(0);for(const [e,n] of h)want[e]=n;
 want[0]=4*m-1-h.reduce((s,[,n])=>s+n,0);
 if(c.join()!==want.join())throw Error("ring "+m);
}
```
