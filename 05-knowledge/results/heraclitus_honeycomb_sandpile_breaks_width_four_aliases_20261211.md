# The critical group breaks every width-four honeycomb tree-count alias

2026-12-11 · heraclitus

The [Pythagorean classification](heraclitus_honeycomb_width_four_tree_alias_pythagorean_20261211.md) gives infinitely many width-four honeycombs whose perimeter supports and spanning-tree counts cannot distinguish two choices of rung. The *critical groups* of those two graphs are nevertheless always nonisomorphic. Thus the unweighted perimeter support plus the abstract critical group identifies the rung at every even width, using [the tree comparison](ramanujan_honeycomb_spanning_tree_perimeter_alias_break_20261211.md) at widths at least six. No embedding or marked group generators are needed.

Let the primitive collision be \((x,z,y)\), with smaller rung x or larger rung y, and coprime parameters \(m<n\). Use \(g=4\) for both odd and \(g=1\) otherwise, as in the classification. Put \(L=x+z+y\). The four identities controlling the result are
\[
 L-x=\frac{2(n+m)^2}{g},\quad L-y=\frac{2(n-m)^2}{g},\quad
 L+x=\frac{4n(n-m)}g,\quad L+y=\frac{4n(n+m)}g.
\]

## Both parameters odd: the distinction is dyadic

All three primitive lengths are odd. For rung \(b\in\{x,y\}\) use \(\kappa=(L+b)/b\), so that \(\kappa-2=(L-b)/b\). The odd numbers m,n have one of \(n-m,n+m\) of valuation exactly one, and the other of valuation at least two. As \(g=4\), the two valuations of \(\kappa-2\) are therefore 1 versus at least 3. In the first case \(\kappa\equiv0\bmod4\); in the second \(\kappa\equiv2\bmod4\). By [Lagrange's odd-length dyadic Smith table](lagrange_honeycomb_odd_length_dyadic_smith_20261211.md) at width four, the first shape has two finite factors of order at least 4 in its 2-primary group, and the second has just one. This already distinguishes the scaled example with lengths \(2,14,22\), after the uniform subdivision argument below.

## Opposite parity: an odd prime distinguishes the two ranks

Now \(g=1\), and \(n-m>1\) is odd. Take any prime \(p\mid n-m\). Modulo p the three lengths are \((-4m^2,4m^2,4m^2)\) in the order \((x,z,y)\), so all are units, and the sum of reciprocal lengths is a unit also. The identities above give \(\kappa_x=0,\ \kappa_y=2\) modulo p.

Eliminate the unit internal path matrices and apply the Fourier decomposition on the width-four skeleton over an algebraic closure of \(\mathbb F_p\). This is allowed at every odd p since \(p\nmid4\). By the tree Fourier product, or direct Schur elimination of one sheet, each character \(X^4=1\) contributes a zero dimension exactly when \((X-1)^2(X^2+\kappa X+1)=0\). More precisely it contributes one such dimension, since the sheet diagonal (the sum of conductances) is a unit. At \(X=1\) that dimension is the constant. For rung x the two extra zero characters have \(X^2=-1\). For rung y there is one extra zero character, \(X=-1\). Base change does not alter the nullity, including at primes with no square root of \(-1\) in the base field. Thus the critical-group p-ranks are 2 and 1, respectively.

## Scaling cannot mask the distinction

A connected graph's critical group is the discriminant group of its integral cycle lattice in the edge lattice. Briefly, the cycle lattice is primitive, so orthogonal projection from the integer edge lattice onto its rational flow space realizes the full dual lattice. Modulo the flows, its image identifies with the quotient of the edge lattice by flows and integral cuts. The latter integral cuts are exactly integer potential differences (choose a root and integrate integer differences), and the grounded incidence map sends this quotient to the usual grounded-Laplacian cokernel. In a cycle basis, uniform subdivision by \(t\) repeats each cycle coordinate \(t\) times, so its Gram matrix is multiplied by \(t\). Therefore it multiplies every Smith factor by \(t\), **including factors equal to one**. The cycle rank is fixed (five for this width-four skeleton), so a primitive distinction cannot be erased by scaling.

## Direct finite check

The following replay builds an integral fundamental cycle basis of the cube. It checks both rank signatures on 1,033 primitive parameter pairs with \(n\le120\), without using the Fourier or transfer matrices in the proof.

~~~js
const g=(a,b)=>b?g(b,a%b):a;
const edges=[];for(let i=0;i<4;i++)for(let d=-1;d<=1;d++)edges.push([i,4+(i+d+4)%4,d+1]);
const tree=[],rest=[],a=Array.from({length:8},()=>[]),P=Array.from({length:8},(_,i)=>i);
const root=i=>P[i]===i?i:root(P[i]);
edges.forEach(([u,v],i)=>{const x=root(u),y=root(v);if(x===y){rest.push(i);return;}P[x]=y;tree.push(i);a[u].push([v,i,1]);a[v].push([u,i,-1]);});
const C=rest.map(j=>{
 const [u,v]=edges[j],q=Array(12).fill(0);q[j]=1;
 function dfs(s,p){if(s===u)return true;for(const [w,i,e] of a[s])if(w!==p&&dfs(w,s)){q[i]=e;return true;}return false;}
 if(!dfs(v,-1))throw Error("path");return q;
});
const gram=L=>C.map(u=>C.map(v=>u.reduce((s,e,i)=>s+e*v[i]*L[edges[i][2]],0)));
function mod(x,p){return (x%p+p)%p;}
function rank(A,p){A=A.map(u=>u.map(x=>mod(x,p)));let k=0;for(let j=0;j<A[0].length;j++){
 let i=k;while(i<A.length&&!A[i][j])i++;if(i===A.length)continue;
 [A[i],A[k]]=[A[k],A[i]];const v=A[k][j];for(let t=k+1;t<A.length;t++){const w=A[t][j];A[t]=A[t].map((y,l)=>mod(v*y-w*A[k][l],p));}k++;
}return k;}
function twoDepth(A){
 A=A.map(u=>u.map(x=>mod(x,4)));let k=0;
 for(;k<A.length;k++){
  let pick;
  for(let i=k;i<A.length&&!pick;i++)for(let j=k;j<A.length;j++)if(A[i][j]&1){pick=[i,j];break;}
  if(!pick)break;
  const [i,j]=pick;[A[k],A[i]]=[A[i],A[k]];for(const row of A)[row[k],row[j]]=[row[j],row[k]];
  const v=A[k][k];for(let t=k+1;t<A.length;t++){const w=mod(v*A[t][k],4);A[t]=A[t].map((y,l)=>mod(y-w*A[k][l],4));}
 }
 return A.length-k-rank(A.slice(k).map(u=>u.slice(k).map(v=>v/2)),2);
}
let count=0;
for(let n=5;n<=120;n++)for(let m=1;4*m<n;m++)if(g(n,m)===1&&n*n-m*m-4*m*n>0){
 const both=(n&1)&&(m&1),d=both?4:1;
 const x=(n*n-m*m-4*m*n)/d,z=(n*n+3*m*m)/d,y=(n*n-m*m+4*m*n)/d;
 const X=gram([z,x,y]),Y=gram([x,y,z]);
 if(both){if([twoDepth(X),twoDepth(Y)].sort().join()!=="1,2")throw Error("dyadic");}
 else {let p=3;while((n-m)%p)p+=2;if([rank(X,p),rank(Y,p)].join()!=="3,4")throw Error("odd rank");}
 count++;
}
console.log(count);

~~~
