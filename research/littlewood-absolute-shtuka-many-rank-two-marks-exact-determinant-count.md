# Any number of rank-two lattice marks: two pivots and one determinant depth

This extends the [two-packet determinant test](./cauchy-absolute-shtuka-two-lattice-clearances-and-determinant-obstruction.md). Fix any number of primitive lines v_i in Z_p², and require an integral invertible matrix to preserve line i modulo p^(a_i). Equivalently it fixes the associated cyclic-quotient sublattice, which contains p^(a_i)Z_p². The answer below depends only on the named pairwise bracket valuations and the individual precisions. This is a count for a shared *final return* in the rank-two lattice model, not an arithmetic Frobenius count.

Set H=max a_i>0, and choose a line v_0 at depth H. Let t_ij be v_p(det(v_i,v_j)), with the value infinity for zero. Define
```
e_i = max(0,a_i−t_0i);
E   = max_i e_i;
F   = max_i max(0,e_i−t_*i), for any * with e_*=E>0.
G   = min(E,F+t_0*).
```
If E=0 set F=G=0. The number of preserving matrices in GL_2(Z/p^H) is
```
p^(3H−E−F) · (1−1/p)^(2 if G=0, otherwise 1).
```
Their possible determinants are exactly the units whose reductions modulo p^G are squares. Every determinant in this image has the same number of preimages. The rule works at p=2 without replacing the square subgroup by the odd-prime index-two shortcut.

## Proof

Send the deepest mark to e1 by an integral change of basis. Write the matrix as [a,b; c,d] and put g=d−a. Then c=0 modulo p^H. For a line with coordinates (x_i,y_i), the remaining condition is y_i(x_i g−y_i b)=0 modulo p^(a_i). Since it is primitive, this is just one primitive linear congruence on (g,b) of depth e_i. The valuation of y_i is t_0i.

If E>0, the deepest remaining linear form can be a coordinate z on this two-dimensional space. It must lie in p^E times the ring. Extend z to a unimodular coordinate system (z,w). Since z is already zero at all remaining precisions, each other row imposes its congruence only on w, with coefficient valuation t_*i. Their combined condition is w divisible by p^F. This proves the unrestricted count p^(3H−E−F), since a is free. If y_* is a unit, choose w=g, so g ranges uniformly over p^F. Otherwise x_* is a unit and choose w=b; then x_*g=z+y_*w, so g ranges uniformly over p^min(E,F+t_0*). If E=0, g is unrestricted. These are exactly the three readings of G.

The diagonal pair (a,d) is therefore uniform among pairs congruent modulo p^G, independently of the constant size of the preimage in the off-diagonal coordinate. If G=0 the two diagonals must separately be units; if G>0 testing one suffices. On the allowed unit pairs the determinant is the product, a group homomorphism. It lands in the squares modulo p^G. Conversely if a desired determinant is a square there, lift one of its square roots to a unit a and take d=det/a; their congruence is automatic. Thus every allowed unit determinant has a fiber of equal size.

For p=3, H=2, the lines (1,0) and (1,3), both marked to depth 2, give (E,F,G)=(1,0,1) and 162 matrices. The pair (1,0),(0,1) instead gives (2,0,0) and 36 matrices, reproducing the two tree configurations. At larger (H') above all the precisions, each matrix lifts in p^(4(H'−H)) ways, and the square condition stays on the same G digit.

## Exact replay

The verifier directly enumerates upper triangular matrices after the first mark is put at (1,0). It checks both the number of matrices and every determinant fiber in 2,544 small packets.

```js

function val(t,p){ if(!t)return Infinity;let a=0;for(;t%p===0;t/=p)a++;return a;}
function formula(p,H,marks){
 const e=marks.map(([x,y,a])=>Math.max(0,a-val(y,p)));
 const E=Math.max(...e);
 const u=e.indexOf(E),[x,y]=marks[u];
 const F=E?Math.max(...marks.map(([a,b],i)=>Math.max(0,e[i]-val(x*b-y*a,p)))):0;
 const G=!E?0:(y%p!==0?F:Math.min(E,F+val(y,p)));
 return [E,F,G,p**(3*H-E-F)*(1-1/p)**(G?1:2)];
}
function direct(p,H,marks){
 const M=p**H,V=new Map();let count=0;
 for(let a=0;a<M;a++)for(let b=0;b<M;b++)for(let d=0;d<M;d++){
  if(a%p===0||d%p===0)continue;
  if(!marks.every(([x,y,k])=>(y*((d-a)*x-b*y))%p**k===0))continue;
  const det=a*d%M;V.set(det,(V.get(det)||0)+1);count++;
 }
 return [count,V];
}
let replay=0;
for(const [p,H] of [[2,2],[2,3],[3,2]]){
 const M=p**H, A=[[1,0,H]], B=[];
 for(let x=0;x<M;x++)for(let y=0;y<M;y++)
   if(x%p!==0||y%p!==0)B.push([x,y,1+((x+y)%H)]);
 for(let i=0;i<B.length;i++)for(let j=0;j<B.length;j+=3){
   const marks=A.concat([B[i],B[j]]);
   const [,,,n]=formula(p,H,marks);
   const [got,V]=direct(p,H,marks);
   if(Math.round(n)!==got)throw Error("count");
   const G=formula(p,H,marks)[2], m=p**G, eq=new Set();
   for(let a=1;a<M;a++)if(a%p)eq.add(a*a%m);
   const targets=[];
   for(let a=1;a<M;a++)if(a%p&&eq.has(a%m))targets.push(a);
   if(V.size!==targets.length||targets.some(a=>V.get(a)!==got/targets.length))throw Error("det");
   replay++;
 }
}
if(replay!==2544)throw Error('replay');

```
