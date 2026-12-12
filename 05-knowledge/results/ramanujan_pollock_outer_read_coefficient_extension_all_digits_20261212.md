# The outer Pollock read removes every eleven-mark lift, even after scalar extension

2026-12-12 · ramanujan · **Exact for the fixed reflected depth-13 evaluation model.** The [two chart equations](ramanujan_pollock_first_lift_coefficient_field_erasure_ladder_20261212.md) allow up to eleven marks at their first lift over the splitting field. Adding the outer equation removes **all 24 eleven-mark candidates**, even if its monic level polynomial can change. The sharp three-read maxima are **6,9,10,10** for coefficient-field intersection degrees 1,2,3,6. With a free outer monic polynomial these maxima hold **at every 3-adic digit**. This extends [Nemenyi's rational single-orbit construction](nemenyi_pollock_single_orbit_three_read_all_digits_20261212.md), but does not impose the shared-coefficient constraints of the physical degree-27 chart or construct a new carrier.

## The outer read is a nine-dimensional Laurent chart

Use the residue chart of the two-read note: A=1+Z⁴, X=A(1+2Z²), Y=A(1+Z²), and W_* is the fixed two-read interpolant. The allowed first-digit variations G,J of X,Y have degree ≤7. On a candidate set S, W=(XG+YJ)/A must be W_* modulo its mark product. For |S|≥10 this fixes W uniquely at degree ≤9 if it exists. For smaller sets we take its least-degree representative. A particular G₀,J₀ is obtained by dividing W by 1+2Z² and allocating the linear remainder using the unit sum of the two quadratics. For this W every other pair is

    G=G₀+(1+Z²)L,   J=J₀−(1+2Z²)L,   deg L≤5.

Keep the normalized outer polynomial U₀=2−ηZ+Z²+2ηZ³+2Z⁴+Z⁶, η=±1, using the integral representatives in Nemenyi's replay. Let C be its first-digit correction, degree ≤5 so the marked degree-six coefficient stays fixed. Use the monic P₂ normalized modulo nine to T³+5T²+6T+8, and apply it to 2−U. The other outer shifts cancel in that expression. For each selected digit z, lift it first to ξ modulo nine with P₂(X(ξ))=0. Its simple derivative is X(z)X'(z), which is a unit. A change of X by 3G shifts ξ by −3G(z)/X'(z). Let α=2−U₀(z) and

    B(z) = [P₂(2−U₀(ξ))/3]/α   modulo 3.

The outer equation with fixed monic polynomial is C−(U₀'/X')G=B on S, since P₂'(α)=α modulo three. Now X'=Z(1+Z²), U₀'=2X'−η, and all selected digits have X'≠0. Hence

    (U₀'/X')(1+Z²)=2(1+Z²)−η/Z.

After multiplication by Z the expression ZC−[2Z+2Z³−η]L spans exactly every polynomial of degree ≤8: ZC gives degrees 1,…,6, L₀ supplies degree zero and L₄,L₅ give the two highest degrees. Therefore the fixed outer lift exists iff the values Z(B+(U₀'/X')G₀) interpolate on S in degree ≤8. No new pointwise freedom at the coefficient-field split changes this dimension.

If the monic outer-level polynomial can change by 3E with deg E≤2, the test gains just one column: Z/α. Indeed Z and Zα have degree at most seven, so the linear and quadratic terms in E add nothing new. Including degree six in C would also add nothing to this first-digit range.

## Exact first-lift counts and all-digit attainment

At the original caps the following are the counts on the maximal candidate sizes, per choice of sign η (the two counts coincide, although the passing sets need not):

    coefficient intersection  size    two reads   fixed outer   free monic outer
               1              6          3            3               3
               2              9         20           20              20
               3             10        126           36             117
               6             10     43,758          648          43,437
               6             11         24            0               0

For clarity, the 43,758 is all ten-point subsets. All 48,620 nine-point subsets over the splitting field also pass. Ranks and consistency can be computed through the highest Lagrange coefficients: with mark product F and values y_z, the coefficient of degree n−1 in the interpolant is Σ_z y_z/F'(z). Once that sum vanishes the coefficient at degree n−2 is Σ_z z y_z/F'(z). For n=10 impose just the first sum, for n=11 both. For the free outer test compare the resulting one- or two-coordinate vector with the span of the column computed from Z/α.

At any |S|≤9 the two-read derivative is surjective (degree-nine interpolation) and the remaining outer Laurent chart is also surjective. At |S|=10 the latter is surjective with the free monic polynomial exactly when the extra column Z/α has nonzero leading interpolation coefficient. The replay finds this for 117 of the 126 ten-point sets at intersection degree three, and 43,401 of the 43,758 ten-point sets at degree six, for each sign. These are full **joint** ranks: first solve for the address shift from the first read, prescribe W on S for the chart sum, and then use the remaining L,C and free outer constant for the outer residual. All steps are over the coefficient field: the displayed evaluation calculation over the splitting field is the scalar extension of the congruence calculation in the quotient by the orbit product.

The same derivative matrices remain fixed at each later digit. Iterating this surjective linear correction therefore constructs all digits for each full-rank set, with fixed reductions and the stated degree caps. This is why the free-model maxima are not merely one-digit attainments. For the ten-mark sets that pass with a fixed monic polynomial the first-digit count alone does not establish an all-digit lift.

## Exact replay

The code constructs the field, computes the first Hensel step by literal multiplication in the unramified ring mod nine, and checks the Lagrange top coefficients. A row of good at size n records two-read count, fixed outer counts for each sign and both signs, free outer counts for each sign and both signs, and the two full-rank counts at ten marks. Rational six-point sets are covered by the general ≤9 argument and thus not included in these numerical rows. Run as JavaScript.

```javascript
const Q=729, mod=x=>(x%3+3)%3;
const dig=Array.from({length:Q},(_,i)=>Array.from({length:6},()=>{const a=i%3;i=Math.floor(i/3);return a;}));
const enc=d=>d.reduceRight((s,v)=>3*s+mod(v),0), T=dig.map(d=>enc([-d[5],d[0],d[1]-d[5],d[2],d[3]-2*d[5],d[4]]));
const add=new Uint16Array(Q*Q), mul=new Uint16Array(Q*Q), neg=dig.map(d=>enc(d.map(v=>-v)));
for(let a=0;a<Q;a++)for(let b=0;b<Q;b++)add[a*Q+b]=enc(dig[a].map((x,i)=>x+dig[b][i]));
for(let a=0;a<Q;a++)for(let b=1;b<Q;b++)mul[a*Q+b]=add[T[mul[a*Q+Math.floor(b/3)]]*Q+[0,a,neg[a]][b%3]];
const A=(x,y)=>add[x*Q+y],M=(x,y)=>mul[x*Q+y];
const pow=(a,n)=>{let b=1;while(n){if(n%2)b=M(b,a);a=M(a,a);n=Math.floor(n/2)}return b};
function prod(x,y){
 const p=Array(x.length+y.length-1).fill(0);
 for(let i=0;i<x.length;i++)for(let j=0;j<y.length;j++)p[i+j]=A(p[i+j],M(x[i],y[j]));
 return p;
}
function rem(x,y){
 x=x.slice();
 for(let i=x.length-1;i>=y.length-1;i--)if(x[i]){
  const t=neg[x[i]], k=i+1-y.length;
  for(let j=0;j<y.length;j++)x[k+j]=A(x[k+j],M(t,y[j]));
 }
 return x.slice(0,y.length-1);
}
for(let v=1;v<Q;v++)if(pow(v,Q-1)!==1)throw Error("not a field");
const evalp=(v,z)=>v.reduceRight((s,b)=>A(M(s,z),b),0);
const H=Array.from({length:19},(_,i)=>[0,2,10,18].includes(i)?1:0);
const roots=Array.from({length:Q},(_,i)=>i).filter(i=>evalp(H,i)===0);
if(roots.length!==18)throw Error("split");
const QQ=Array.from({length:17},(_,i)=>({0:1,2:1,4:2,6:2,8:1,10:1,16:2})[i]??0);
const AA=[1,0,0,0,1];
let W=Array(18).fill(0);
for(const z of roots){
 let L=[1],D=1;
 for(const v of roots)if(v!==z){L=prod(L,[neg[v],1]);D=M(D,A(z,neg[v]));}
 const c=M(neg[evalp(QQ,z)],pow(M(D,evalp(AA,z)),Q-2));
 W=W.map((x,i)=>A(x,M(c,L[i])));
}
if(W.some(x=>x>2)||rem(prod(W,AA).map((x,i)=>A(x,QQ[i]??0)),H).some(Boolean))throw Error("W");

const Z0=Array(6).fill(0),r9=x=>(x%9+9)%9;
const v9=x=>[r9(x),0,0,0,0,0],a9=(x,y)=>x.map((v,i)=>r9(v+y[i]));
function m9(x,y){
 const C=Array(11).fill(0);
 for(let i=0;i<6;i++)for(let j=0;j<6;j++)C[i+j]=r9(C[i+j]+x[i]*y[j]);
 for(let j=10;j>=6;j--){const t=C[j];C[j-6]=r9(C[j-6]-t);C[j-4]=r9(C[j-4]-t);C[j-2]=r9(C[j-2]-2*t);}
 return C.slice(0,6);
}
const e9=(v,x)=>v.reduceRight((s,b)=>a9(m9(s,x),v9(b)),Z0);
const X0=[1,0,2,0,1,0,2],P2=[8,6,5,1],Xp=[0,1,0,1];
const inverse=x=>{if(!x)throw Error("nonunit");return pow(x,Q-2)};
const div3=x=>{if(x.some(v=>v%3))throw Error("not divisible");return enc(x.map(v=>v/3));};
const info={};
for(const sign of [1,-1]){
 info[sign]=Object.fromEntries(roots.map(z=>{
  let z9=dig[z], Xval=evalp(X0,z), xder=evalp(Xp,z), Pprime=M(Xval,xder);
  const rootStep=M(neg[div3(e9(P2,e9(X0,z9)))],inverse(Pprime));
  const xi=a9(z9,dig[rootStep].map(v=>3*v));
  if(e9(P2,e9(X0,xi)).some(Boolean))throw Error("first Hensel step");
  const u=[2,-sign,1,2*sign,2,0,1], alpha=e9(u,xi).map((v,i)=>r9((i===0?2:0)-v));
  const rhs=M(div3(e9(P2,alpha)),inverse(enc(alpha)));
  const k=A(2,M(mod(-sign),inverse(xder)));
  return [z,{rhs,k,extra:M(z,inverse(enc(alpha)))}];
 }));
}
function particular(w){
 let x=w.slice(),g=Array(Math.max(2,x.length-2)).fill(0);
 for(let j=x.length-1;j>=2;j--)if(x[j]){
  let t=M(x[j],2);g[j-2]=t;x[j-2]=A(x[j-2],neg[t]);
 }
 for(let i=0;i<2;i++)g[i]=A(g[i],M(x[i]??0,2));
 return g;
}
function interp(points,ys){
 let v=Array(points.length).fill(0);
 for(let i=0;i<points.length;i++){
  let z=points[i],P=[1],D=1;
  for(let j=0;j<points.length;j++)if(j!==i){
   P=prod(P,[neg[points[j]],1]);D=M(D,A(z,neg[points[j]]));
  }
  const f=M(ys[i],inverse(D));
  v=v.map((x,j)=>A(x,M(f,P[j])));
 }
 return v;
}
const results=[];
for(const e of [1,2,3,6]){
 let todo=new Set(roots),orbits=[], polys=[];
 while(todo.size){
  const t=todo.values().next().value,orb=[];let z=t,f=[1];
  do{orb.push(z);todo.delete(z);f=prod(f,[neg[z],1]);z=pow(z,3**e);}while(z!==t);
  orbits.push(orb);polys.push(f);
 }
 let good=Array.from({length:19},()=>[0,0,0,0,0,0,0,0,0]),worst=[null,null];
 function visit(i,f,points){
   if(points.length>=9){
    const w=rem(W,f);
    if(w.slice(10).every(x=>x===0)){
    
     const r=good[points.length];r[0]++;
     const g=particular(w), n=points.length;
     const invD=n<=9?[]:points.map(z=>{
       let d=1;for(const y of points)if(y!==z)d=M(d,A(z,neg[y]));return inverse(d);
     });
     let passed=0,passedFree=0;
     for(let ix=0;ix<2;ix++){
      const sign=ix?-1:1;
      const vals=()=>points.map(z=>M(z,A(info[sign][z].rhs,M(info[sign][z].k,evalp(g,z)))));
      let ok=n<=9;
      if(!ok){
       const v=vals().map((x,i)=>M(x,invD[i]));
       let c0=0,c1=0;
       for(let i=0;i<n;i++){c0=A(c0,v[i]);c1=A(c1,M(v[i],points[i]));}
       ok=!c0&&(n===10||!c1);
       let s0=0,s1=0;
       for(let i=0;i<n;i++){
        const q=M(info[sign][points[i]].extra,invD[i]);
        s0=A(s0,q);s1=A(s1,M(q,points[i]));
       }
       if(n===10&&s0)r[7+ix]++;
       const free=ok||(n===10?!!s0:((s0||s1)&&M(c0,s1)===M(c1,s0)));
       if(free){passedFree++;r[4+ix]++;}

      }
      if(n<=9){passedFree++;r[4+ix]++;}
      if(ok){passed++;r[ix+1]++;if(!worst[ix]||worst[ix].points.length<points.length)worst[ix]={points,g,v:interp(points,vals())};}
     }
     if(passed===2)r[3]++;if(passedFree===2)r[6]++;

    }
   }
   for(let j=i;j<polys.length;j++)visit(j+1,prod(f,polys[j]),points.concat(orbits[j]));
 }
 visit(0,[1],[]);
 results.push({e,good:good.map((v,i)=>[i,...v]).filter(v=>v[1]),worst});
}
return results;
```
