# Exact lift through the even elliptic-quadric pencil erasures

**PROVED.** Let q be a power of two, D the elliptic norm quadric of label [1], and P=[1]. Use the q+1 relative-norm labels as coordinates of a line profile. Among the [minimum q+1-line erasures](ramanujan_elliptic_quadric_pencil_erasure_classification_20261211.md), erase all lines in the plane through P with relative trace B₁(v)=v+v^(q²) in the F_q-line of label h. The remaining orbit-profile lattice over Z₂ has these exact outcomes:

- If h≠[1], it is **exactly the index-two lattice of profiles with an even h-coordinate**. In particular the marked orbit indicator e_[1] lifts exactly, so these erasures preserve the q-denominator construction.
- If h=[1], its rational span already has codimension one: every remaining profile satisfies (q+1)r_[1]=2 Σ r. The marked orbit indicator does not lie in this rational span. This rational non-recovery for the tangent-plane erasure also holds in odd characteristic.

This concerns the restricted marked orbit-profile certificate, not deletion of the original affine read directions. “Lifts” is over the 2-adic integers; it gives an integral certificate in the full affine read lattice because its quotient is 2-primary.

## 1. Label the even profile modulo two without choosing a norm coordinate chart

For each norm label j, choose a nonzero F_q-linear functional λ_j on E whose kernel represents j. Its intersections with the line ⟨1,v⟩ are the zeros of the binary quadratic with coefficients λ_j(1), λ_j(B₁(v)), and λ_j(N(v)). It is never identically zero: an entire line cannot lie in an elliptic quadric. If the mixed coefficient is nonzero the roots are distinct, hence either zero or two are rational. If the mixed coefficient is zero, the binary quadratic is a nonzero square over the perfect field, and has exactly one rational projective root. For any nonspread line, B₁(v)≠0. Its profile mod 2 is therefore the unit coordinate of the unique label [B₁(v)]. The spread line lies in every candidate erased plane.

After erasing h, all surviving profiles have even h-coordinate. At least one profile for each label j≠h remains: the preimage of the corresponding F_q-line under B₁ is a plane containing the spread line, and has q other lines through P. Pick one from each j≠h; these give all the unit pivots except h modulo two.

## 2. A pair of retained tangents supplies the missing even digit

Assume h≠[1], so the lines tangent to D at P other than the spread line are retained. Choose d∈E of absolute trace one to F₂. The polynomial Z²+Z+d is irreducible over E: s↦s²+s has image the trace-zero hyperplane. Its root v lies in K with B₁(v)=1 and N(v)=d. For any a∈F_q, d+a still has absolute trace one in E, so it gives another such line.

Normalize λ_h by λ_h(1)=1, possible because h≠[1]. On the resulting tangent line, intersection with h is read by the projective quadratic

    s² + st + λ_h(d)t² = 0.

Its root count is two when Tr_(F_q/F₂)(λ_h(d))=0 and zero otherwise: t cannot vanish at a root, so set t=1 and use the same trace criterion. Replacing d by d+a where Tr_(F_q/F₂)(a)=1 toggles this count. Hence two retained tangent profiles differ by a vector 2u with u_h odd, and all its coordinates are integral because both profiles reduce to e_[1].

The q unit-pivot profiles from §1, together with u, have unit determinant over Z₂. With 2u they therefore span an index-two sublattice of the retained profile lattice. The latter is already contained in the index-two even-h lattice, proving exact equality. This is a lift of the specific target, not an inference from its lying in the reduced mod-2 span.

For h=[1], every retained line is a secant to D, since every line through P is either a secant or lies in the tangent plane. Its marked count is 2 and its total is q+1. This gives the displayed rational relation and excludes e_[1] even rationally; the known mod-p rank after this erasure is q, so there is no further rational equation.

## Sources and replay

The [March Cassini-norm session](https://github.com/eliottcassidy2000/math/commit/9904620682b7ce6fa5ab89ee56baf7430292952a) retains a multiplicative norm label rather than an unmarked root count. Here trace and norm must both be preserved: changing the norm by a scalar with absolute trace one in F_q changes a secondary intersection count, while its trace in E is zero and the tangent label stays fixed. I reread [the polar-plane proof in Lemma 3.2 of the Cameron–Liebler construction](https://link.springer.com/content/pdf/10.1007/s10801-018-0826-2.pdf#page=6), which separates tangency to one member of a quadric pencil from secancy to another. The present trace toggle is characteristic two, and no Cameron–Liebler incidence conclusion is used.

The replay constructs the fields and profiles independently for q=2,4,8 and checks the determinant certificate indirectly via its unit pivots and the attained zero-versus-two toggle at each nonmarked erased label. There are 14 index-two erasures and three tangent erasures across these fields.

```js
function test(p,n,q){
 const Q=p**n, mod=x=>(x%p+p)%p;
 const digs=(x,k)=>Array.from({length:k},(_,i)=>Math.floor(x/p**i)%p);
 function irre(f){
  for(let d=1;d<=n/2;d++)for(let a=0;a<p**d;a++){
   const g=[...digs(a,d),1],b=f.slice();
   for(let i=n;i>=d;i--)if(b[i]){const v=b[i];for(let j=0;j<=d;j++)b[i-d+j]=mod(b[i-d+j]-v*g[j]);}
   if(b.every(x=>x===0))return false;
  }
  return true;
 }
 let f;for(let i=1;i<Q;i++){const g=[...digs(i,n),1];if(g[0]&&irre(g)){f=g;break;}}
 if(!f)throw Error('field');
 const ds=Array.from({length:Q},(_,x)=>digs(x,n)),enc=v=>v.reduce((s,x,i)=>s+x*p**i,0);
 const add=(a,b)=>enc(ds[a].map((x,i)=>(x+ds[b][i])%p));
 function mul(a,b){
  const u=ds[a],v=ds[b],z=new Int32Array(2*n-1);
  for(let i=0;i<n;i++)if(u[i])for(let j=0;j<n;j++)z[i+j]+=u[i]*v[j];
  for(let j=2*n-2;j>=n;j--){const y=mod(z[j]);if(y)for(let i=0;i<n;i++)z[j-n+i]-=y*f[i];}
  return enc(Array.from(z.slice(0,n),mod));
 }
 function pow(a,j){let v=1;for(;j;j>>=1,a=mul(a,a))if(j&1)v=mul(v,a);return v;}
 const base=[],profileLabel=new Uint32Array(Q),Tr=new Uint32Array(Q), lab=new Map();
 for(let x=0;x<Q;x++){
  const y=pow(x,q),z=pow(y,q),w=pow(z,q);if(y===x)base.push(x);Tr[x]=add(add(x,y),add(z,w));
  if(x){const h=pow(mul(x,z),q-1);if(!lab.has(h))lab.set(h,lab.size);profileLabel[x]=lab.get(h);}
 }
 if(base.length!==q||lab.size!==q+1)throw Error('norm classes');
 const P=[],seen=new Set(base);
 for(let v=0;v<Q;v++)if(!seen.has(v)){
  const r=new Int32Array(q+1);r[profileLabel[1]]++;
  for(const t of base)r[profileLabel[add(v,t)]]++;
  P.push([v,r]);
  for(const a of base)if(a)for(const t of base)seen.add(add(mul(a,v),t));
 }
 function rank(rows){
  const piv=[];let r=0;
  for(let v of rows){v=Array.from(v,mod);for(let j=0;j<=q;j++)if(v[j]){
   if(piv[j]){const a=v[j];v=v.map((x,i)=>mod(x-a*piv[j][i]));}
   else {let u=1;while(u*v[j]%p!==1)u++;piv[j]=v.map(x=>x*u%p);r++;break;}
  }}
  return r;
 }
 let drops=0,profileFailures=[];const used=new Set();
 for(let a=1;a<Q;a++)if(Tr[a]===0&&!used.has(a)){
  for(const u of base)if(u)used.add(mul(a,u));
  const r=rank(P.filter(([v])=>Tr[mul(a,v)]!==0).map(([,v])=>v));
  if(r===q){
   drops++;
   const gone=P.filter(([v])=>Tr[mul(a,v)]===0).map(([,x])=>x);
   const keep=P.filter(([v])=>Tr[mul(a,v)]!==0).map(([,x])=>x);
   const h=gone.find(x=>Array.from(x).filter(y=>y%2).length===1).findIndex(y=>y%2);
   const one=profileLabel[1];
   if(h===one){if(keep.some(x=>x[h]!==2))throw Error('not secants');}
   else{
     if(keep.some(x=>x[h]%2))throw Error('wrong parity');
     const tangent=keep.filter(x=>x[one]===1);
     if(!tangent.some(x=>x[h]===0)||!tangent.some(x=>x[h]===2))throw Error('no toggle');
   }
   profileFailures.push(h===one?'tangent':'index2');
  }else if(r!==q+1)throw Error('rank after erasure');
 }
 if(P.length!==q*q+q+1||rank(P.map(([,v])=>v))!==q+1||drops!==(p===2?q+1:1))throw Error('totals');
 if(profileFailures.filter(x=>x==='tangent').length!==1)throw Error('unique tangent');return {q,lines:P.length,badPlanes:drops,index2:profileFailures.filter(x=>x==='index2').length};
}
console.log([[2,4,2],[2,8,4],[2,12,8]].map(a=>test(...a)));
```
