# One named spectral contact per observable Gallai phase

On a fixed marked-triangle and indexed-degree fiber, Gallai quotient flips preserve the old skew characteristic polynomial. [Gauss characterized the phases invisible to the entire one-apex spectrum](https://github.com/eliottcassidy2000/math/commit/cf13e23464f145711ba5828ca06bb14f6aa490ee): the regular modules remain invisible. Here each other phase has **one literal, predetermined apex contact** that reads it in the fourth coefficient, regardless of all ancestor or descendant choices. The exact minimum binary valuation of that fourth-coefficient response is a local degree-contrast invariant and can be arbitrarily high.

Fix a marked Gallai tree on the labeled vertices; fix one representative quotient per non-linear node. A phase surviving the degree vector occurs only at a weighted-balanced quotient: if its child sizes are \(w_i\) and its sign matrix is \(s\), then \(sw=0\). This can also be read from [Hadamard's degree decomposition](https://github.com/eliottcassidy2000/math/commit/5fd5b59bc081c99837c3be0dac37b4054d283692). A linear quotient is determined by the relative child degree means because its weighted wins strictly increase along its order. Let \(d_i=S_i\mathbf1_i\) be the internal skew degree vector in child \(i\); the fixed indexed degrees give \(d_i\) by subtracting the child's mean. Write \(X=S^2\).

Take \(u\) in child \(i\) and \(v\) in child \(j\ne i\) of a selected node. When comparing two members of the fiber,
\[
 \Delta X_{uv}=(s'_{ij}-s_{ij})(d_i(u)-d_j(v)).
\]
In the matrix product, vertices outside the node give a constant contribution because their arcs to the node are uniform. Vertices in a third child give products of two quotient signs, unchanged under one conjugate phase. The two endpoint children supply \(s_{ij}(d_i(u)-d_j(v))\); their internal degree vectors are fixed. Thus this entry reads just the phase at the first common node of \(u,v\). From the same formula, \(\Delta X\mathbf1=0\): sum over other children, using weighted balance and the zero sum of every \(d_j\), and apply for each possible first common node. The diagonal is also fixed.

Adding one apex with contact sign vector \(b\) multiplies the old skew determinant \(\det(I-tS)\) by
\[
 1+t^2 b^\top(I-tS)^{-1}b.
\]
The old determinant is fixed throughout the fiber: completely reversing an individual module preserves it by Schur complement, since its external block has rank at most one and \(\mathbf1^\top(I-tS_M)^{-1}\mathbf1\) is even in \(t\); a quotient flip is the complete reversal followed by the complete reversals of its children. Use \(b=\mathbf1-2(e_u+e_v)\). The difference of the physical fourth coefficients is exactly
\[
 b^\top\Delta X b =8\Delta X_{uv}.
\]
In particular it is zero if that phase is unchanged and is exactly \(\pm16(d_i(u)-d_j(v))\) if changed. A nonregular child forces one of these contrasts to be nonzero, since each child has mean internal skew degree zero. Choosing such a pair from the known degree data gives one nonadaptive probe per visible phase. If all children are regular and the quotient is weighted-balanced, there is no such contrast and the entire one-apex experiment is blind to that phase.

## Sharp fourth-coefficient price

For an isolated flip at the selected node, define
\[
 \nu=\min_{i\ne j,\ u\in i,\ v\in j} v_2(d_i(u)-d_j(v)),
 \qquad v_2(0)=+\infty.
\]
Every physical single-apex fourth coefficient agrees mod \(2^{4+\nu}\), and the selected two-minus contact separates mod \(2^{5+\nu}\) when \(\nu\) is finite: for any sign vector \(b=\mathbf1-2x\), the difference is \(8\sum_{u<v}x_ux_v\Delta X_{uv}\). This is a price for the fourth coefficient, not an assertion that higher coefficients have no different precision behavior.

For any \(r\ge1\), let one child be the ordered sum of a singleton, a regular tournament of order \(2^r-1\), and a singleton. Its internal skew degrees are \(2^r,0,-2^r\). Use two regular children of the same order and a cyclic quotient on the three. The quotient is degree-balanced, the phase is observable, and this coefficient price is exactly \(4+r\), arbitrarily large. The usual six-vertex example gives the first scale with child-degree contrast.

## Exact replay

The code checks 5,718 named-pair comparisons in nested balanced fibers, including concurrent ancestor and descendant flips, as well as the physical fourth-coefficient identities.

```js

function leaf(M){return {M,n:M.length};}
function tr(n){return leaf(Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>Math.sign(j-i))));}
function reg(n){return leaf(Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?0:(j-i+n)%n<=(n-1)/2?1:-1)));}
function cycle(z,i=-1){return {z,i,n:z.reduce((a,b)=>a+b.n,0)};}
const phase=(a,b)=>((b-a+3)%3===1?1:-1);
function entry(T,i,j,m){
 if(T.M)return T.M[i][j];
 const get=k=>{let a=0;while(k>=T.z[a].n)k-=T.z[a++].n;return [a,k];};
 const [a,u]=get(i),[b,v]=get(j);
 if(a===b)return entry(T.z[a],u,v,m);
 return phase(a,b)*(T.i>=0&&(m>>T.i&1)?-1:1);
}
function owner(T,i,j,base=0){
 if(T.M)return null;
 const get=k=>{let a=0,p=0;while(k>=T.z[a].n){const q=T.z[a++].n;k-=q;p+=q;}return [a,k,p];};
 const [a,u,p]=get(i),[b,v,q]=get(j);
 if(a===b)return owner(T.z[a],u,v,base+p);
 const d=(C,k)=>Array.from({length:C.n},(_,j)=>entry(C,k,j,0)).reduce((x,y)=>x+y,0);
 return [T.i,phase(a,b),d(T.z[a],u)-d(T.z[b],v)];
}
const sq=S=>S.map(row=>row.map((_,i)=>row.reduce((z,x,k)=>z+x*S[k][i],0)));
const build=(T,m)=>Array.from({length:T.n},(_,i)=>Array.from({length:T.n},(_,j)=>entry(T,i,j,m)));
const pairscore=(X,u,v)=>X.reduce((a,row,i)=>a+row.reduce((b,x,j)=>b+x*(i===u||i===v?-1:1)*(j===u||j===v?-1:1),0),0);
const nested=cycle([cycle([tr(3),reg(3),reg(3)],1),cycle([reg(3),reg(3),reg(3)],2),cycle([tr(3),tr(3),tr(3)],3)],0);
let ncheck=0;
for(const T of [nested,cycle([tr(2),tr(2),tr(2)],0),cycle([tr(3),reg(3),reg(3)],0)]){
 const X=sq(build(T,0)), mmax=T===nested?16:2;
 for(let m=0;m<mmax;m++){
  const Y=sq(build(T,m));
  for(let u=0;u<T.n;u++)for(let v=u+1;v<T.n;v++){
   const z=owner(T,u,v), exp=z&&z[0]>=0&&(m>>z[0]&1)?-2*z[1]*z[2]:0;
   const got=Y[u][v]-X[u][v];
   if(got!==exp||pairscore(Y,u,v)-pairscore(X,u,v)!==8*exp)throw Error([m,u,v,exp,got]);
   ncheck++;
  }
 }
}
console.log(ncheck);
```
