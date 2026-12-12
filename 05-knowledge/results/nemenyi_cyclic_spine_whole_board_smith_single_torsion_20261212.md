# Exact Smith decomposition of the whole cyclic spine board

[Lagrange's directed triangle of blocks](https://github.com/eliottcassidy2000/math/blob/084308425f80e335f9fc62e5a333cd1e3111d3e2/05-knowledge/results/lagrange_cyclic_same_tournament_arbitrary_prime_seam_20261212.md) isolates an arbitrary binary comparison block inside a strong tournament with common path endpoints. Here the **full** board splits integrally, and we can control all its torsion, not just the selected block.

## All three slots split off integrally

Use the same construction: three groups of $m+1$ vertices, charts $U_0,U_1,U_2$ strictly upper triangular, cyclic intergroup arcs, and outer endpoints $a,b$ with the sole backward endpoint chord $b\to a$. A spine with rotation $g$ uses the groups $g-1,g,g+1$ in that order. Compare upper rotation $g$ with lower rotation $h$. There are $3m+4$ ports. The full zero-diagonal binary board is integrally equivalent to
\[
 I_4\ \oplus\ \bigoplus_{i=0}^2 (U_{g+i-1}+U_{h+i-1}^{\mathsf T})
\tag{1}
\]
with subscripts modulo three.

Indeed, put $\ell=m+1$ and use zero-based port positions. The endpoint chord contributes just the two entries at $(0,3\ell)$ and $(3\ell,0)$ and no other entry involving those ports. Each internal slot contributes its indicated $m$-square block. The only remaining nonzero entries are the all-one rectangles between the sets of ports $[1,\ell]$ and $[2\ell,3\ell-1]$, in both directions: a first-slot vertex and a last-slot vertex see the backward intergroup orientation. The ports $\ell$ and $2\ell$ are the boundary ports within the rectangles, not internal to any slot. Subtract the boundary row from every other row on its own side, and then the boundary column from every other column on its side. This preserves all three internal blocks and leaves just a two-by-two exchange matrix on the two boundary ports. Together with the endpoints this gives four unit pivots. All operations are unimodular.

In particular, **all six distinct-rotation comparisons have the same whole-board Smith list**. Their block multiset changes only by reordering or transposing all three blocks. The middle slot can distinguish rotations that the full Smith list cannot. The three equal-rotation comparisons also have one common list, separately.

## One designed nonunit, with no other torsion anywhere

For every integer $q\ge2$ there is a board as above on $O(\log q)$ tournament vertices whose full Smith list has one nonzero nonunit $q$ and no other torsion. Its rank profile at all primes, after subtracting its characteristic-zero nullity, drops by one exactly at the prime divisors of $q$.

Take the binary acyclic path network from the isolation proof. Its vertices start at $s$ and end at $t$ in topological order, every path from $s$ to $t$ has even length, and there are exactly $q$ such paths. In detail, binary bit stages are joined by two internally disjoint length-two paths, and each nonzero bit stage has a private length-two exit to $t$. With $d$ network vertices and upper adjacency $A$, the binary unit upper triangular matrix $D=I+A$ has $(D^{-1})_{s,t}=q$. Set
\[
 B=\begin{pmatrix}D&e_t\\e_s^{\mathsf T}&0\end{pmatrix}.
\]
Elimination over the integers gives $D\oplus[-q]$. Now move the last column of $B$ to the **first** position, shifting the other columns one step right. Call the result $M$ of order $m=d+1$. Its diagonal is zero. The strict upper part $U$ consists precisely of $D$ in the first $d$ rows and last $d$ columns, hence has $d$ unit Smith entries and one zero. The strict lower part $V^{\mathsf T}$ has just two ones, in distinct rows and columns: the moved $e_t$ at $(t,0)$ and the relocated $e_s^{\mathsf T}$ at $(d,s+1)$. Its only nonzero Smith entries are two units. Here $s=0$ and $t=d-1>0$.

Choose $(U_0,U_1,U_2)=(U,V,0)$ and distinct rotations with $h=g+1$. Formula (1) gives $M,\ V,\ U^{\mathsf T}$ and the four boundary units. Thus the entire board has Smith list
\[
 \underbrace{1,\ldots,1}_{2d+6},\quad q,\quad
 \underbrace{0,\ldots,0}_{d}.
\]
No projection, cancellation of unknown torsion, or appeal to a modular rank heuristic is needed. Since the port board belongs to ordered Hamiltonian charts, this does not give an ordinary tournament-isomorphism invariant or an absolute shtuka. It gives simultaneous integral control on every port of a particular marked comparison.

## Replay (integer arithmetic)

The first part checks (1) by literal row and column operations for all 4,689 boards from the original three-chart bank. The second checks the shift construction for all $2\le q\le96$: the path count, the full target determinant, the triangular unit minor and the two unit pivots in the lower block.

```js
const assert=x=>{if(!x)throw Error("check")};
const range=n=>Array.from({length:n},(_,i)=>i);
const zero=n=>range(n).map(()=>Array(n).fill(0));
function upper(m,z){
 const U=zero(m);
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){U[i][j]=z&1;z>>=1;}
 return U;
}
let count=0;
for(let m=1;m<=3;m++){
 const l=m+1,n=3*l+2,bound=1<<(m*(m-1)/2),L=range(m);
 for(let x=0;x<bound;x++)for(let y=0;y<bound;y++)for(let z=0;z<bound;z++){
  const U=[x,y,z].map(i=>upper(m,i));
  const group=i=>Math.floor((i-1)/l),slot=i=>(i-1)%l;
  function arc(i,j){
   if(i>j)return !arc(j,i);
   if(i===0||j===n-1)return i!==0||j!==n-1;
   const g=group(i),h=group(j);
   if(g!==h)return (g+1)%3===h;
   return slot(j)===slot(i)+1||!U[g][slot(i)][slot(j)-1];
  }
  const spine=g=>[0,...range(3*l).map(t=>1+l*((g+2+Math.floor(t/l))%3)+t%l),n-1];
  for(let g=0;g<3;g++)for(let h=0;h<3;h++){
   const a=spine(g),b=spine(h),N=n-1,C=zero(N),E=zero(N);
   for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
    C[i][j]=+!arc(a[i],a[j+1]);C[j][i]=+!arc(b[i],b[j+1]);
   }
   for(let i=1;i<l;i++)for(let j=0;j<N;j++)C[i][j]-=C[l][j];
   for(let i=2*l+1;i<3*l;i++)for(let j=0;j<N;j++)C[i][j]-=C[2*l][j];
   for(let j=1;j<l;j++)for(let i=0;i<N;i++)C[i][j]-=C[i][l];
   for(let j=2*l+1;j<3*l;j++)for(let i=0;i<N;i++)C[i][j]-=C[i][2*l];
   E[0][3*l]=E[3*l][0]=E[l][2*l]=E[2*l][l]=1;
   for(let k=0;k<3;k++)for(const i of L)for(const j of L)
    E[k*l+1+i][k*l+1+j]=U[(g+2+k)%3][i][j]+U[(h+2+k)%3][j][i];
   assert(String(C)===String(E));count++;
  }
 }
}
assert(count===4689);
function det(A){
 A=A.map(r=>r.map(BigInt));
 let s=1n,p=1n;
 for(let k=0;k<A.length-1;k++){
  if(A[k][k]===0n){
   const j=A.findIndex((r,i)=>i>k&&r[k]!==0n);
   if(j<0)return 0n;[A[k],A[j]]=[A[j],A[k]];s=-s;
  }
  const x=A[k][k];
  for(let i=k+1;i<A.length;i++)for(let j=k+1;j<A.length;j++)
   A[i][j]=(x*A[i][j]-A[i][k]*A[k][j])/p;
  for(let i=k+1;i<A.length;i++)A[i][k]=0n;
  p=x;
 }
 return s*A.at(-1).at(-1);
}
for(let q=2;q<=96;q++){
 const b=q.toString(2).split("").reverse().map(Number),S=[0],edges=[];
 let d=1;
 for(let i=0;i<b.length-1;i++){
  const u=d++,v=d++,w=d++;
  edges.push([S[i],u],[S[i],v],[u,w],[v,w]);S.push(w);
 }
 const ends=[];
 for(let i=0;i<b.length;i++)if(b[i]){ends.push(d);edges.push([S[i],d++]);}
 const t=d++;
 for(const u of ends)edges.push([u,t]);
 const A=zero(d),f=Array(d).fill(0);f[t]=1;
 for(const [i,j] of edges)A[i][j]=1;
 for(let i=d-2;i>=0;i--)for(let j=i+1;j<d;j++)f[i]-=A[i][j]*f[j];
 assert(f[0]===q);
 const M=zero(d+1);
 for(let i=0;i<d;i++)for(let j=0;j<d;j++)M[i][j+1]=+(i===j)+A[i][j];
 M[t][0]=M[d][1]=1;
 assert(M.every((r,i)=>r[i]===0));
 const L=M.flatMap((r,i)=>r.flatMap((v,j)=>i>j&&v?[[i,j]]:[]));
 assert(String(L)===String([[t,0],[d,1]]));
 assert(det(M.slice(0,d).map(r=>r.slice(1)))===1n);
 const u=det(M);assert(u===BigInt(q)||u===-BigInt(q));
}
```
