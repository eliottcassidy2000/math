# At the degree boundary the direction gluing sees relation rank and self-pairing separately

2026-12-12. Continue the [deep extension formula](lagrange_direction_gluing_overlapping_relations_deep_field_and_cross_ratio_20261212.md). For k directions over F_(p^f), keep D=k−2<p, E=f(d−1)≥2, and weaken the degree bound to D<f(p−1). Let R be the normalized relation space from that note, t its dimension, and s the rank of the form
`(r,r′) ↦ Σ_i Σ_(x∈F_q) r_i(x) r′_i(x) mod p`
on R. Then the entire p-primary gluing group is
```
C_E^(m−k+1−2t+s) ⊕ C_(E−f)^(k−1) ⊕ C_(E−1)^(2t−2s) ⊕ C_(E−2)^s,
m=k(q−1), C_j=Z/p^j, C_0 omitted.
```
That is the extra read when the product degree is too high for automatic cancellation. The block dimension and the pairing contribute differently: at fixed t, changing s exchanges two middle factors for one higher and one lower factor, so the group order cannot detect it.

The finite-difference proof gives p-torsion normalized profile relations of degree ≤D. Their sums over F_q still vanish, so constant kernel directions reduce inside the marginal subspace R^⊥. The normalized relations reduce to the full space R, which now meets R^⊥ in the radical of dimension t−s. Extend a basis of that radical, independent from the wing constants (the normalized functions vanish at zero), to a basis of R^⊥ modulo p. Then extend with s complementary relation directions and with remaining coordinates to a full basis. Lift using actual synthesis kernel representatives rescaled by p^(E−1) for the relation directions, and by p^(E−f) for constants. Because E≥2, even the s complementary kernel directions multiplied by p^(E−1) lie in the marginal image; they are in its already-short coordinates. Consequently t−s long factors shorten by one and s short factors shorten again. Constants still shorten k−1 long factors by f. This proves the formula.

## The first genuinely overlapping four-point boundary over F9

Take the four linear forms (x,y,x+y,x+cy) on F9², c≠0,1. The exact lists are:

| Cross-ratio label c | Relation dimension t | Pairing rank s | Smith group |
|---|---:|---:|---|
| 2 in F3 | 7 | 3 | 18 mod 9, 8 mod 3 |
| any c outside F3 | 6 | 0 | 17 mod 9, 12 mod 3 |

The matroid is the same in both cases. This is distinct from the disjoint-circuit result where the F3 exception disappears after extension, and distinct from the earlier five-against-five split on the F9 projective line.

The t calculation is the cross-ratio bilinear form calculation from the previous note: four additive dimensions and three quadratics for c=2; four additive and two quadratics for c outside F3. Additive profiles pair with everything as zero because products involving one linear profile have degree at most three in two F3 coordinates, below the sum threshold four. For c=2=-1, the four quadratic profiles are all the same quadratic Q. On the three-dimensional homogeneous quadratic space over F3 the ordinary pairing is nondegenerate: in basis x²,xy,y² it pairs x² with y² and xy with itself. Repeating the pairing four times leaves it unchanged mod 3, so s=3.

For c outside F3, the balanced quadratic profile may be written Q(x)=Tr(bx²), by the subfield argument with g=1. Its coefficient tuple is proportional to (c−1,c−c²,−c,1). Summing Tr(ux²)Tr(vx²) over F9 leaves only the degree-eight term, yielding −Tr(u v³). The tuple pairing is therefore multiplied by the sum of the four norms of its coefficients:
`(1+Norm(c))(1+Norm(c−1))`.
This is zero for c outside F3. If both norms were one, Norm(c−1)=Norm(c)−Tr(c)+1 would give Tr(c)=1, hence c would satisfy X²−X+1=(X+1)² and lie in F3. Thus s=0. The two effects visible in the table are distinct: moving c loses a quadratic dimension, but it also silences the three-dimensional self-pairing of the base-field case. No conclusion about the actual ordinal gluing in Erdős #592 follows.

## Exact replay

Adapt the [earlier modular board replay](fermat_direction_gluing_disjoint_circuits_extension_fields_20261212.md) to each of the seven nondegenerate cross-ratio labels, with F9=F3[z]/(z²+1).

```js
const mod=(a,n)=>(a%n+n)%n;
function calc(p,poly,forms,s){
 const f=poly.length,d=forms[0].length,q=p**f,N=q**d,n=N/q,E=f*(d-1);
 const digits=x=>Array.from({length:f},(_,i)=>Math.floor(x/p**i)%p);
 const enc=a=>a.slice(0,f).reduceRight((s,x)=>s*p+mod(x,p),0);
 const add=(x,y)=>enc(digits(x).map((v,i)=>v+digits(y)[i]));
 function mul(x,y){
  const a=digits(x),b=digits(y),z=Array(2*f-1).fill(0);
  for(let i=0;i<f;i++)for(let j=0;j<f;j++)z[i+j]+=a[i]*b[j];
  for(let i=z.length-1;i>=f;i--)for(let j=0;j<f;j++)z[i-f+j]-=mod(z[i],p)*poly[j];
  return enc(z);
 }
 const P=Array.from({length:N},(_,x)=>{
  const a=Array.from({length:d},(_,i)=>Math.floor(x/q**i)%q);
  return forms.map(l=>l.reduce((s,v,i)=>add(s,mul(v,a[i])),0));
 });
 const k=P[0].length,m=k*(q-1);
 const A=P.slice(1).map(u=>{const f=new Int32Array(m);u.forEach((v,i)=>{if(v)f[i*(q-1)+v-1]=1});return f;});
 const inv=(a,b)=>{let x=a,y=b,u=1,v=0;while(y){const t=Math.floor(x/y);[x,y]=[y,x-t*y];[u,v]=[v,u-t*v];}if(x!==1)throw Error("not a unit");return mod(u,b);};
 // Retain an image-generating subset after column elimination. Rows of A are columns of B.
 let r=0;const order=Array.from({length:m},(_,i)=>i);
 for(;r<m;r++){
  let a=-1,b=-1,h=n;
  search:for(let i=r;i<A.length;i++)for(let j=r;j<m;j++){
   let v=A[i][order[j]];if(!v)continue;
   let f=1;while(v%p===0){v/=p;f*=p}
   if(f<h){a=i;b=j;h=f;if(f===1)break search;}
  }
  if(a<0)break;
  [A[a],A[r]]=[A[r],A[a]];[order[b],order[r]]=[order[r],order[b]];
  const c=order[r],v=inv(A[r][c]/h,n/h);
  for(let i=r+1;i<A.length;i++)if(A[i][c]){
   const f=(A[i][c]/h*v)%(n/h);
   for(let j=r;j<m;j++){const j0=order[j];A[i][j0]=mod(A[i][j0]-f*A[r][j0],n);}
  }
 }
 const wings=A.slice(0,r).map(f=>Array.from({length:k},(_,i)=>{
  const a=Array.from(f.slice(i*(q-1),(i+1)*(q-1)));return [mod(-a.reduce((x,y)=>x+y,0),n),...a];
 }));
 const B=P.map(x=>Int32Array.from(wings,f=>mod(x.reduce((s,t,i)=>s+f[i][t],0),n)));
 const ct=Array(E+1).fill(0);
 for(let u=0;u<r;u++){
  let a=-1,b=-1,v=E;
  fire:for(let i=u;i<N;i++)for(let j=u;j<r;j++){
    let x=B[i][j];if(!x)continue;
    let w=0;while(x%p===0){w++;x/=p;}
    if(w<v){[a,b,v]=[i,j,w];if(!w)break fire;}
  }
  if(a<0)break;
  ct[E-v]++;[B[a],B[u]]=[B[u],B[a]];
  for(let i=u;i<N;i++)[B[i][b],B[i][u]]=[B[i][u],B[i][b]];
  const h=p**v,y=inv(B[u][u]/h,n/h);
  for(let i=u+1;i<N;i++)if(B[i][u]){
   const z=(B[i][u]/h*y)%(n/h);
   for(let j=u;j<r;j++)B[i][j]=mod(B[i][j]-z*B[u][j],n);
  }
 }

 const t=m-A.slice(0,r).filter(f=>f.some(v=>v%p)).length;
 const w=Array(E+1).fill(0);
 w[E]=m-k+1-2*t+s;if(E>f)w[E-f]+=k-1;w[E-1]+=2*(t-s);if(E>2)w[E-2]+=s;
 if(w.join()!==ct.join())throw Error(JSON.stringify({p,f,d,forms,t,ct,w}));
 return {p,f,d,forms,t,s,ct};
}
for(const [c,s] of [[2,3],[3,0],[4,0],[5,0],[6,0],[7,0],[8,0]])console.log(calc(3,[1,0],[[1,0],[0,1],[1,1],[1,c]],s));
```
