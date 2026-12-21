# Shorter hidden Gram clock: fail at the boundary, not in the interior

By removing one more silent row from [Hadamard's scalar clock](https://github.com/eliottcassidy2000/math/blob/2c3c0947b9f9cd0c4d00fd2614a688a774de405b/research/hadamard-hidden-gram-clock-optimal-zero-cross-column.md), **m+k−1** positive dyadic ties suffice to force every nonzero hidden lift to have full rank k for each tested 2≤k≤30, where m=k(k+1)/2. This is 34 rather than 35 ties at k=7. The scalar-linear lower bound remains correct: the feasible linear space here is two-dimensional and the singular boundaries are rejected by the nonlinear image test. Not a lower bound or a Moore construction.

Keep the m unit directions u_i, in order e_1,…,e_k followed by (3e_i+4e_j)/5 for lexicographically increasing i<j. Take the cyclic r_i=u_i+u_(i+1), y_i=u_i−u_(i+1) of the cited construction, and only k−2 silent rows, indexed by e_1 through e_(k−2). Write R,Y for their row matrices. R is injective as before: Rv=0 makes the squared evaluations on all directions equal, so vv^T scalar, impossible for k≥2 unless v=0. Use the cited skew extension JR=Y, the exposure B=−P_(im R)^perp+J, and the same circuit z_i=e_i and closing z_0=−1 on the row-coordinate space.

A surviving PSD block is A=RSR^T for PSD S. Its cross column must be in im A, and, up to a common sign, its entries on cyclic rows are r_i^T S y_i and its silent entries zero. Cyclic entries sum to zero by telescoping. Thus if the cross column is Rv, v is in
```
U = {v : v_1=…=v_(k−2)=0, (Σu_i)·v=0},
```
a line. Fix a nonzero generator w, with last coordinates (Σ(5u_i)_k, −Σ(5u_i)_(k−1)). All admissible S are of the form aI+βD, where D is a rational symmetric matrix whose evaluations on the unit directions have consecutive differences proportional to (u_i+u_(i+1))·w. Explicitly compute g_i=(5u_i)·w, f_1=0, f_(i+1)=f_i−g_i−g_(i+1); the final difference wraps by Σg_i=0. Take the integer D satisfying u_i^T D u_i=24f_i. Since the m projectors form a basis of Sym_k, this determines D uniquely and proves that the entire joint linear solution set is a pencil, with v a nonzero constant multiple of βw.

**Boundary test.** If w is cyclic for D (the columns w,Dw,…,D^(k−1)w are independent), then D has simple spectrum and w has nonzero component in each eigenline. A nonzero PSD member of the pencil with β≠0 can be singular only at an extremal eigenline, hence w is not in its image. The exact cross-column condition v∈im S then fails. A nonzero feasible member is therefore positive definite, and such members exist (S=I and nearby perturbations). This gives the rank claim rather than only an upper bound.

**Signed tests.** A failed signed lift supplies a linear functional annihilating all chosen signed differences but not the intended kernel. Its square can be added to the intended Gram, keeping every tie and creating a nonzero rank-one hidden block. The preceding image test excludes this, so every signed lift passes. As in the original construction, clearing rational denominators then scaling into a full-support dyadic subject list makes the comparisons actual positive dyadic ties. The count is m+(k−2)+1.

## Exact finite replay
This uses a prime modulus only for a nonzero integer Krylov determinant; it makes no asymptotic assumption about D. It checks every k from 2 through 30, with determinant 162387 mod 1000003 at k=7.
```js
function check(k,p=1000003) {
 const us=[];
 for(let i=0;i<k;i++)us.push([[i,5]]);
 for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)us.push([[i,3],[j,4]]);
 const w=Array(k).fill(0);
 for(const a of us)for(const [j,v] of a) {
   if(j===k-1)w[k-2]+=v; if(j===k-2)w[k-1]-=v;
 }
 const g=us.map(a=>a.reduce((s,[j,v])=>s+v*w[j],0));
 const f=[0];for(let i=1;i<g.length;i++)f.push(f[i-1]-g[i-1]-g[i]);
 if(f.at(-1)-g.at(-1)-g[0]!==0)throw Error("cycle");
 const D=Array.from({length:k},(_,i)=>Array.from({length:k},(_,j)=>+(i===j)*24*f[i]));
 for(let i=k;i<g.length;i++){
   const a=us[i][0][0],b=us[i][1][0];
   D[a][b]=D[b][a]=25*f[i]-9*f[a]-16*f[b];
 }
 const mod=x=>((x%p)+p)%p;
 const M=[];let v=w.map(mod);
 for(let i=0;i<k;i++){M.push(v);v=D.map(r=>mod(r.reduce((s,x,j)=>s+mod(x)*v[j],0)));}
 const inv=x=>{let a=1,b=p-2;while(b){if(b%2)a=a*x%p;x=x*x%p;b=Math.floor(b/2)}return a};
 let det=1;
 for(let i=0;i<k;i++){
   let j=i;while(j<k&&!M[j][i])j++;
   if(j===k)return 0;
   if(i!==j){[M[i],M[j]]=[M[j],M[i]];det=mod(-det);}
   const x=M[i][i];det=det*x%p;const y=inv(x);
   for(let j=i+1;j<k;j++){const c=M[j][i]*y%p;
     for(let h=i+1;h<k;h++)M[j][h]=mod(M[j][h]-c*M[i][h]);
   }
 }
 return det;
}
if(check(7)!==162387)throw Error("rank seven");
for(let k=2;k<=30;k++)if(!check(k))throw Error("lost cyclicity");
```

The next question is to prove cyclicity uniformly or remove another silent row while ruling out every singular PSD direction in the larger pencil. Neither has been proved here.
