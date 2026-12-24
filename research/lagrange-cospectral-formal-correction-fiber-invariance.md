# The whole formal first correction is invariant under common-fiber inflation

The [parity-resolved core wiring](https://github.com/eliottcassidy2000/math/commit/f7b8fd357d25524441ee18eb9766635e879896f5) sums the [defect-one expansion](https://github.com/eliottcassidy2000/each-problem/commit/e9bc0cf4c62a61bc44194bc677b478e51f03109c) into figure-eight, theta and dumbbell products of analytic matrix functions without constant term. This yields an **exact formula for the resummed formal relative correction** of the cospectral founder pair. It still does not bound the actual finite-(N) remainder at (z=1).

Let A,A' be equal-spectrum regular founder matrices on n sites, and put the same regular b-site fiber F over every site in either board. On the inflated board, N=nb. For each of the chain functions f of the wiring, f(0)=0 and
```
f(A_inflated z/N)_(ix,jy)
 = (1/b) f(zA/n)_ij + 1[i=j] f(zF/N)_xy .
```
This follows from the orthogonal splitting into block-constant modes and fiber modes. The formula holds also coefficientwise; every matrix f(zA/n) and f(zF/N) has zero row and column sums, and the base traces of f agree across founders.

**Claim:** the difference ΔC₁(z) on the inflated pair is exactly its value on the founders, for every b. Proof term by term in the finite wiring:
- Figure eight: the product of two founder diagonal terms gives the founder result after counting b labels and multiplying by N. Each mixed term is a common fiber diagonal mean times a founder trace, which cancels. The all-fiber term cancels outright.
- Theta: the product of three founder entries gives the founder result after counting b² pairs and multiplying by N. With exactly one fiber factor, the physical sum of that factor is zero (both endpoints in the same fiber). With exactly two fiber factors, the remaining founder value is a diagonal term whose sum is a common trace. The all-fiber term cancels.
- Dumbbell: a founder bridge has zero row and column sums and kills every mixed term with a fiber loop in its origin or destination, since the fiber is the same at all sites. A fiber bridge likewise kills every term in which either loop is a founder diagonal (constant on the physical fiber). Its remaining all-fiber term cancels.

Thus this formal relative correction needs no limiting fiber model at all. Formally dividing the two full degree series cancels their common leading spectral determinant, leaving ΔC₁(z)/N to first order at each fixed degree.

## Founder evaluation

For the [explicit nine-site reversal](https://github.com/eliottcassidy2000/each-problem/commit/1e7c0d36e663e0cfb8a097fd9f67ca33fb486613), after minus before, the finite resolvent expression gives
```
ΔC₁(1) ≈ −0.01393815688695
figure eight  +0.00000645495039
theta         −0.01390994820247
dumbbell      −0.00003466363487
```
The replay uses floating arithmetic for these displayed approximations; the defining finite sum is a rational expression at z=1. Its degree-six coefficient agrees with the exact −256/9⁵. Independent signed motif elimination gives the next coefficient −28,416/9⁷; restoring the common cycle factor (whose level-two coefficient tends to 1) gives **lim NΔW₈ = −49,152/9⁷**, though the founders' own degree-eight coefficients tie. So keeping only degree six does not give even the formal correction.

```js
const wiring=()=>{
const shapes=[{name:"8",ends:[[0,0],[0,0]],aut:8},{name:"theta",ends:[[0,1],[0,1],[0,1]],aut:12},{name:"dumbbell",ends:[[0,0],[0,1],[1,1]],aut:8}];
const F=[0,1,-1,2,-6];
function match(h,par,dir){
 if(!h.length)return [[[],0]];
 const [a,...r]=h,all=[];
 if(!par[a])for(const [S,k] of match(r,par,dir))all.push([S,k+1]);
 for(const b of r)if(par[a]===par[b]&&dir[a]!==dir[b])for(const [S,k] of match(r.filter(x=>x!==b),par,dir))all.push([[...S,[a,b]],k+1]);
 return all;
}
return shapes.map(({name,ends,aut})=>{
 const d=ends.length,h=ends.flat(), H=h.map((_,j)=>j),V=[H.filter(j=>h[j]===0),H.filter(j=>h[j]===1)],weights={};
 for(let x=0;x<1<<(2*h.length);x++){
  const par=H.map(j=>x>>j&1),neg=H.map(j=>x>>(j+h.length)&1),dir=H.map(j=>neg[j]^(j&1));
  const opts=V.map(L=>match(L,par,dir));if(opts.some(e=>!e.length))continue;
  for(let cut=0;cut<1<<d;cut++){
   let valid=true,tag=[],sgn=1;const uncut=[];
   for(let j=0;j<d;j++){
    const i=2*j,k=i+1,a=par[i],b=par[k],s=neg[i],t=neg[k];
    if(cut>>j&1){tag.push("C"+(a+b));if((a&s)^(b&t))sgn*=-1;}
    else {if(s!==t){valid=false;break} tag.push("P"+(a^b));if((a^b)&s)sgn*=-1;uncut.push([i,k]);}
   }
   if(!valid)continue;
   // Numeric F includes the Möbius sign at the branches; cut weight is in C.
   for(const [p,b] of opts[0])for(const [q,e] of opts[1]){
    const linked=H.slice(),find=i=>linked[i]===i?i:find(linked[i]);let ok=true;
    for(const [a,b] of [...uncut,...p,...q]){const i=find(a),j=find(b);if(i===j){ok=false;break} linked[i]=j;}
    if(!ok)continue;
    const key=tag.join(",");weights[key]=(weights[key]||0)+sgn*(V[0].length?F[b]:1)*(V[1].length?F[e]:1);
   }
  }
 }
return {name,aut,weights:Object.fromEntries(Object.entries(weights).filter(x=>x[1]))}
});
};
const evaluate=(wired)=>{
const rows=[156,105,58,480,202,337,389,294,23],m=9;
const A=rows.map((v,i)=>rows.map((_,j)=>i===j?0:(v>>j&1?1:-1)/m)),B=A.map((r,i)=>r.map((x,j)=>i<3&&j<3?-x:x));
const I=A.map((r,i)=>r.map((_,j)=>+(i===j)));
const mult=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((v,x,k)=>v+x*B[k][j],0)));
const sub=(A,B)=>A.map((r,i)=>r.map((v,j)=>v-B[i][j]));
const neg=A=>A.map(r=>r.map(x=>-x));
const add=(A,B)=>A.map((r,i)=>r.map((v,j)=>v+B[i][j]));
const inv=(A)=>{let D=A.map((r,i)=>r.concat(I[i]));for(let k=0;k<m;k++){let s=k;for(let i=k+1;i<m;i++)if(Math.abs(D[i][k])>Math.abs(D[s][k]))s=i;[D[k],D[s]]=[D[s],D[k]];let v=D[k][k];D[k]=D[k].map(x=>x/v);for(let i=0;i<m;i++)if(i!==k){const q=D[i][k];D[i]=D[i].map((x,j)=>x-q*D[k][j])}}return D.map(r=>r.slice(m))};
const series=(S,max)=>{const T=[I,S];for(let k=2;k<=max;k++)T.push(mult(T[k-1],S));return T};
function calc(A,degree){
const T=series(A,8);let dict={};
if(degree){
for(const [k,min,step,s] of [["P0",2,2,1],["P1",1,2,1],["C0",4,4,-1],["C1",3,4,-1],["C2",2,4,-1]]){
 dict[k]=[];for(let i=min;i<=degree;i+=step)dict[k].push({p:i,A:s<0?neg(T[i]):T[i]});
}
}else{
const r=inv(sub(I,T[2])),s=inv(sub(I,T[4]));
for(const [k,M] of [["P0",mult(T[2],r)],["P1",mult(T[1],r)],["C0",neg(mult(T[4],s))],["C1",neg(mult(T[3],s))],["C2",neg(mult(T[2],s))]])dict[k]=[{p:0,A:M}];
}
const result={};
for(const {name,aut,weights} of wired){
 let val=0;
 for(const [tag,c] of Object.entries(weights)){
 const edges=tag.split(",").map(x=>dict[x]),pv=[];
 function rec(p){
  if(pv.length<edges.length){for(const v of edges[pv.length])if(p+v.p<=degree){pv.push(v);rec(p+v.p);pv.pop()}return}
  if(p!==degree)return;
  for(let i=0;i<m;i++)for(let j=0;j<(name==="8"?1:m);j++){
   if(name==="8")val+=c*pv[0].A[i][i]*pv[1].A[i][i];
   if(name==="theta")val+=c*pv[0].A[i][j]*pv[1].A[i][j]*pv[2].A[i][j];
   if(name==="dumbbell")val+=c*pv[0].A[i][i]*pv[1].A[i][j]*pv[2].A[j][j];
  }
 }
 rec(0);
 }
 result[name]=val*m/aut;
}
return result;
}
return [0,4,6,8].map(deg=>{const a=calc(A,deg),b=calc(B,deg),delta=Object.fromEntries(Object.keys(a).map(k=>[k,b[k]-a[k]]));return {deg,a,b,delta,total:Object.values(delta).reduce((a,b)=>a+b,0)}})
};
console.log(evaluate(wiring()));
```

The [Divoux–Wang leading determinant](https://arxiv.org/html/2610.23755v1#S5.Prop1) and [short-minor reduction](https://github.com/eliottcassidy2000/each-problem/commit/c27daa4ac29f1cb7a5525979e1cb5b07e1ea5d97) do not by themselves show that the difference in actual Hamilton ratios is ΔC₁(1)/N+o(1/N). The resolvent evaluation computes the whole candidate; a uniform higher-defect or permanent-minor error estimate is still required.
