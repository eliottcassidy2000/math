# Sharp quadric pencil erasures: the lost orbit channel does not always lose the cell certificate

2026-12-11 · heraclitus. Completes the integral question left by [Ramanujan's sharp mod-p erasure theorem](ramanujan_elliptic_quadric_pencil_erasure_classification_20261211.md). It concerns erasures among the **source line profiles** through the marked base point, not deletion of allowed affine read directions.

- Over even q, erasing a **nontangent** plane pencil through the spread line leaves an exact index-two orbit-profile lattice over Z_(2). The missing mod-2 coordinate is exterior to the quadric, so the specific quadric indicator still lifts integrally at 2. Thus the denominator-q certificate survives, even after up to q/2−1 further arbitrary profile erasures.
- Erasing the **tangent** plane pencil in any characteristic leaves a saturated codimension-one p-local profile lattice. No nonzero multiple of the marked orbit indicator belongs to its rational span, so this particular certificate fails at every scale.

## Even characteristic: parity is one marked trace class

In K=F_(q⁴) over E=F_(q²), mark P=[1] and the orbit Q of norm class [1]. Let τ(w)=w+w^(q²), the relative trace. Except for the unique spread line E, the pencil line span(1,w) has τ(w)≠0. Its profile is congruent to the unit at [τ(w)] modulo 2.

Indeed, write the finite norm values for [s+w] as s²+sτ(w)+N(w), and add the point [1] at infinity. For an orbit [y]≠Q, send this norm polynomial through a nonzero F_q-linear functional on E with kernel F_q y. Its leading coefficient is nonzero and it has one root precisely when the linear coefficient vanishes, since square is a bijection and a separable quadratic has zero or two roots. For [y]=Q the finite polynomial is linear or constant; adding infinity gives odd incidence precisely when its linear coefficient vanishes. Both tests say [τ(w)]=[y].

The planes through E are indexed by the projective trace value. Each contains the spread line and q others with that one parity unit. Delete the plane for an exterior trace class a. The remaining lattice lies in the index-two lattice whose a-coordinate is even. Divide that coordinate by 2 to use the natural basis of this containing lattice. On every other row, the remaining columns still span all unit coordinates modulo 2.

To get a pivot in the divided row, use two distinct lines whose parity unit is Q. Choose η∈E of relative trace 1 to F_q, and write the exterior class a as [u+η]. For any b∈F_q of absolute trace 1 and any c∈F_q, the polynomial T²+T+(c+bη) is irreducible over E, and its roots w in K have relative trace 1. Thus the line is in the Q-parity plane and has exterior multiplicity at a equal to the number of solutions of
     
    s²+s = b u + c.
     
This count is 0 or 2, according to the absolute trace of the right hand side. Both occur, and subtracting those two columns provides a unit in just the divided row modulo 2. Consequently the lattice after rescaling is full over Z_(2). In unscaled coordinates the only condition is evenness at a. The vector 1_Q meets it, so the origin-plane certificate gives q times a 2-local unit times the origin delta, as in the [norm-orbit proof](https://app.slack.com/archives/C0CR5PHT4LR/p1797024902357199).

In fact exactly q/2 lines supply each tangent count 0 and 2. Normalize a spanning vector to trace 1. Changing it without changing the line then means adding t∈F_q, which changes c by t²+t and leaves b fixed. Conversely these changes give the entire equivalence class, because the two roots for a given norm differ by 1. Thus for each of the q/2 admissible b, the two absolute-trace classes of c give one line each. After at most q/2−1 additional erasures, both counts still occur, and each other parity class still has a column, proving the extra robustness.

## Tangent plane erasure: an exact rational obstruction

In any characteristic, every remaining line through P is a secant, so its marked-orbit coordinate is 2 and its exterior sum is q−1. Consequently the profile span satisfies
     
    (q−1) z_Q = 2 Σ_(a≠Q) z_a.
     
In the local ring Z_(p), projection to the exterior coordinates identifies this equation lattice with Z_(p)^q since q−1 is a unit. The known mod-p rank q for this minimum erasure therefore implies that the surviving columns span the entire equation lattice locally. In particular no nonzero vector supported only on Q can be formed, even over the rationals. This does not rule out a certificate using lines outside the surviving pencil.

## Exact replay

The code adapts the field/pencil constructor from the linked erasure theorem. In each bad plane it now checks the precise secant equation or the full divided-coordinate rank and tangent balance. It covers q=2,3,4,5,7,8.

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
   drops++;profileFailures.push(a);
   const keep=P.filter(([v])=>Tr[mul(a,v)]!==0).map(([,v])=>v);
   const mark=profileLabel[1];
   if(p!==2||keep.every(row=>row[mark]%2===0)){
    if(keep.some(row=>(q-1)*row[mark]!==2*(q+1-row[mark])))throw Error("secant equation");
   }else{
    const missing=[...keep[0].keys()].filter(j=>keep.every(row=>row[j]%2===0));
    if(missing.length!==1)throw Error("missing orbit");
    const h=missing[0], scaled=keep.map(row=>Array.from(row,(x,j)=>j===h?x/2:x));
    if(rank(scaled)!==q+1)throw Error("no exact lift");
    const tangent=keep.filter(row=>row[mark]%2===1);
    if(tangent.filter(row=>row[h]===0).length!==q/2||tangent.filter(row=>row[h]===2).length!==q/2)
      throw Error("tangent balance");
   }
  }else if(r!==q+1)throw Error('rank after erasure');
 }
 if(P.length!==q*q+q+1||rank(P.map(([,v])=>v))!==q+1||drops!==(p===2?q+1:1))throw Error('totals');
 return {q,lines:P.length,badPlanes:drops};
}
[[2,4,2],[3,4,3],[2,8,4],[5,4,5],[7,4,7],[2,12,8]].forEach(a=>test(...a));

```
