# Cubic-line Gram frames survive to Paley(243), but their cross read vanishes

[Cauchy](https://github.com/eliottcassidy2000/math/blob/fb22470b6b99dd4a044c5a9d293ff34861d93920/05-knowledge/results/cauchy_paley27_cubic_line_signed_frame_erasures_20261212.md) found an exact oriented cross-Gram at order 27. It is not a uniform reconstruction by the same cross operator. This note gives the two ordinary Gram matrices at all odd ternary orders and finite-exact cross values at 27, 243, and 2187.

Let q=3^n with n odd. Rows are affine F₃-lines L in Paley(q), columns are points c. Put M(L,c)=1 if c beats all of L, −1 if it loses to all, and 0 otherwise. Let U=|M| and K_{x,y}=χ(y−x). We have
     
    d = (q−1)(q−3)/24,
    MᵀM = [q(q−3)/24] I − [(q−3)/24] J,
    UᵀU = [(q−3)(q+1)/32] I + [(q−3)(q−7)/96] J,
    MᵀU = α_q K.
     
Here d is the common diagonal of the ordinary Gram matrices. The exact cross coefficients are
     
    α_27 = −3,    α_243 = 0,    α_2187 = −231.
     
In particular at **243**, the signed and unsigned frames each recover every mean-zero signal, with positive squared gains **2,430** and **1,830**, but their column spaces are orthogonal and their cross matrix is identically zero. The sign has not vanished from the tournament or from *all* line observations, only from this cross read. This contrasts with intrinsic reconstruction from the full card data.

## All-scale proof for the ordinary matrices and cross shape

The square-affine group has exactly two orbits on distinct ordered point pairs: arcs and their reverses. Reflection preserves line supports and reverses every source/sink sign. Thus the ordinary Gram matrices have one constant off-diagonal entry apiece, while the cross matrix has zero diagonal and opposite entries on the two orbits. This proves its form α_q K even when α_q=0.

By the [four-card count](https://github.com/eliottcassidy2000/math/blob/b13ad16ca35c40308180d7551c63a2253b11e9fc/05-knowledge/results/hardy_paley_ternary_line_four_vertex_sampling_and_arc_bijection_20261212.md), each line has (q−3)/8 source marks and as many sink marks. Its signed row sums to zero and its unsigned row sums to (q−3)/4. The number of lines is q(q−1)/6. Counting supports by transitivity gives d=(q−1)(q−3)/24, and using the row sums determines the ordinary off-diagonal entries from d. At 243, multiplying by I−J/q centers the unsigned read; its orthogonality to the signed read follows even without centering.

## Exact comparison at one arc

Since 0→1, it suffices to enumerate at (0,1). For q=243 the joint counts for the only four patterns with both entries nonzero are (in the order −−,−+,+−,++):
     
    145, 150, 150, 145.
     
The two opposite-direction terms are exactly equal. At q=27 those entries are 1,3,0,1, and at q=2187 they are 12376,12537,12306,12376. Their asymmetry is precisely α_q. This leaves open a closed all-degree expression for α_q; the three values are not evidence of a recurring zero. An archive link of a different kind: the q=243 signed gain 2,430 also counts red edges in the [four-relation ternary cores](https://github.com/eliottcassidy2000/math/blob/92a9f855bdc68f1ec5d124b3bed14334a8b2d91b/05-knowledge/results/euclid_erdos151_four_relation_three_orbits_nine_phases_20261212.md); the matrix eigenvalue is not that count.

```js
const digs=(a,n)=>Array.from({length:n},(_,i)=>(a/3**i|0)%3);
const enc=v=>v.reduce((a,x,i)=>a+((x%3+3)%3)*3**i,0);
function polyrem(a,b,m){
 const z=digs(a,m);
 let d=0;while(3**(d+1)<=b)d++;
 const t=digs(b,d+1);
 for(let i=m-1;i>=d;i--)if(z[i]%3)for(let j=0;j<=d;j++)z[i-d+j]-=t[j]*(z[i]%3+3)%3;
 return enc(z.slice(0,d));
}
function field(n){
 const q=3**n,F=Array.from({length:q},(_,i)=>digs(i,n));
 // A reducer with monic leading term.
 let mod;
 outer:for(let a=q+1;a<2*q;a++){
  for(let j=1;j*2<=n;j++)for(let b=3**j;b<2*3**j;b++)if(!polyrem(a,b,n+1))continue outer;
  mod=F[a-q];break;
 }
 const add=(x,y)=>enc(F[x].map((v,i)=>v+F[y][i]));
 const neg=x=>enc(F[x].map(v=>-v));
 function mul(x,y){
  const A=F[x],B=F[y],c=Array(2*n-1).fill(0);
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)c[i+j]+=A[i]*B[j];
  for(let j=c.length-1;j>=n;j--)for(let i=0;i<n;i++)c[j-n+i]-=(c[j]%3)*mod[i];
  return enc(c.slice(0,n));
 }
 const chi=Array(q).fill(-1);chi[0]=0;
 for(let x=1;x<q;x++)chi[mul(x,x)]=1;
 // Use c=0 and c=1, the latter beats -1.
 let diag=0, mm=0, uu=0, mu=0, mu2=0;
 const counters=Array.from({length:3},()=>Array(3).fill(0));
 for(let d=1;d<q;d++)if(chi[d]===1){
  for(let x=0;x<q;x++){
   let y=add(x,d), z=add(x,neg(d));
   if(x>y||x>z)continue;
   const A=chi[x]===chi[y]&&chi[x]===chi[z]?chi[x]:0;
   const B=chi[add(x,2)]===chi[add(y,2)]&&chi[add(x,2)]===chi[add(z,2)]?chi[add(x,2)]:0;
   diag+=A*A;mm+=A*B;uu+=Math.abs(A*B);mu+=A*Math.abs(B);mu2+=B*Math.abs(A);counters[A+1][B+1]++;
  }
 }
 return {q,mod,diag,mm,uu,mu,mu2,counters};
}

const out=[3,5,7].map(field);
for(const u of out){
 const {q,diag,mm,uu,mu,mu2}=u;
 if(diag!==(q-1)*(q-3)/24 || mm!==-(q-3)/24 || uu!==(q-3)*(q-7)/96 || mu!==-mu2)
  throw Error(JSON.stringify(u));
}
if(out.map(u=>u.mu).join()!=="-3,0,-231")throw Error("cross counts");
console.log(out);
```
