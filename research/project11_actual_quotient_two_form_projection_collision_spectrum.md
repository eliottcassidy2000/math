# Dropping one quotient read loses a digit in every off-diagonal stratum

Start with the [2,605 actual mod-25 fourth-defect quotients](https://github.com/eliottcassidy2000/math/blob/b3344cbf6f24856dc29d93eb9886c1033f8f30d2/research/project11_actual_fourth_defect_movable_quotient_three_reads.md), using its explicit optimal three-form bank (u,v,w).

**No two fixed integral linear forms can confine the ambiguity to one named residue stratum.** Each of the twenty off-diagonal donor-residue strata has 125 distinct quotients, with the same coefficient vector modulo 5 inside each stratum. A pair of mod-25 linear forms has only 25 choices for the two second digits once its first digits are fixed. Thus every off-diagonal stratum has collisions. This holds for arbitrary pairs of integral linear forms on the original five coefficients, not just projections of (u,v,w).

For a rank-two projection of **this specific three-form bank**, the loss is more precise. Each off-diagonal stratum is a full 125-point lift fiber of (u,v,w), because that bank is injective and all three first digits are fixed. Every projected second-digit word is therefore attained by exactly five distinct quotients in that stratum. The best two-form projection gives **475 distinct reports** overall, achieved by (v−4u,w−4u). It preserves 18 distinct off-diagonal residue labels out of 20, and keeps the diagonal residue separate. Its full ambiguity histogram is five singleton reports, 420 five-element reports, and 50 ten-element reports. The singletons come from the diagonal only. This does not claim optimal compression among all pairs of original five-coefficient forms.

For the projection optimum, a rank-two residue map on the three reports has a one-dimensional kernel in F5^3. Enumerate its 31 projective directions. On an off-diagonal stratum only the projected first digit matters because its second digits fill the whole two-dimensional space. The diagonal image likewise has a fixed first digit, and the number of its second-digit reports is determined by the reduced map on differences. Consequently changing lifts of one residue map only translates second-digit images within residue fibers and does not change the total image size: an off-diagonal collision always merges full fibers, and a shared diagonal/off-diagonal fiber is already full. The replay finds a unique best projective direction (1,4,4), with 475 reports; the next best gives 450. A residue-rank at most one map has at most five output residues and hence at most 125 reports, so it cannot improve the optimum. The chart is local and finite, not a statement about the Lean-selected ratio.

## Replay
```js
const mod=(x,m)=>((x%m)+m)%m, V=(...v)=>Array.from({length:5},(_,i)=>v[i]||0), add=(x,y,m=25)=>x.map((v,i)=>mod(v+y[i],m)), mul=(x,y,m=25)=>{
 const a=Array(9).fill(0);for(let i=0;i<5;i++)for(let j=0;j<5;j++)a[i+j]+=x[i]*y[j];for(let i=8;i>=5;i--){a[i-5]+=a[i];a[i-4]+=a[i];}return a.slice(0,5).map(x=>mod(x,m));
}, scale=(a,c,m=25)=>a.map(x=>mod(c*x,m)),
 ev=(a,x,m=25)=>a.slice().reverse().reduce((b,c)=>add(mul(b,x,m),V(c),m),V()),
 eq=(a,b)=>a.every((x,i)=>x===b[i]),
 tr=a=>{let s=V();for(let j=0;j<5;j++)s=add(s,ev(a,V(j,1),5),5);return s;};



function fixture(k){
 const M=5**k,Y=V(0,1);
 let w=2;for(let d=5;d<M;d*=5){for(let h=0;h<5;h++)if(((w+h*d)**2+1)%(5*d)===0){w+=h*d;break;}}
 let S=V(1,1);for(let i=1;i<k;i++){let a=V(1);for(let j=0;j<5;j++)a=mul(a,S,M);a=add(a,scale(add(S,V(1),M),-1,M),M);S=add(S,a,M);}
 const Ss=[Y,S,ev(S,S,M),ev(S,ev(S,S,M),M)],wts=[1,w,-w,-1];
 function op(y,j){
  const ys=Ss.map(s=>ev(y,s,M)),D=add(ys[1],scale(ys[0],-1,M),M), t=add(V(1),scale(D,-1,M),M);let b=V(1), c=V(1);
  for(let i=1;i<k;i++){c=mul(c,t,M);b=add(b,c,M);}
  const r=mul(add(ys[j],scale(ys[0],-1,M),M),b,M);
  return v=>{
   const x=Ss.map((s,l)=>scale(ev(v,s,M),wts[l],M));
   return add(add(x[j],scale(x[0],-1,M),M),scale(mul(r,add(x[1],scale(x[0],-1,M),M),M),-1,M),M);
  };
 }
 const unitInv=a=>{let [x,y,b,d]=[1,0,a,M];while(d){let q=Math.floor(b/d);[b,d]=[d,b-q*d];[x,y]=[y,x-q*y];}if(b!==1)throw Error("not a unit");return mod(x,M);};
 function solve(a,b,t){
  const y=V(0,1,5*a,5*t,5*b),A=Array.from({length:5},(_,i)=>{const v=V();v[i]=1;return op(y,2)(v)});
  const B=Array.from({length:5},(_,row)=>[...A.slice(1).map(col=>col[row]),mod(-A[0][row],M)]);
  for(let c=0;c<4;c++){
   let r=B.findIndex((row,i)=>i>=c&&row[c]%5!==0);
   if(r<0)throw Error("no rank");
   [B[r],B[c]]=[B[c],B[r]];const u=unitInv(B[c][c]);B[c]=B[c].map(x=>mod(x*u,M));
   for(let i=0;i<5;i++)if(i!==c){let a=B[i][c];B[i]=B[i].map((x,j)=>mod(x-a*B[c][j],M));}
  }
  const v=V(1,...B.slice(0,4).map(row=>row[4]));if(B[4][4])return null;
  return {y,v,E:op(y,3)(v).map(x=>x/5)};
 }
 return {solve,M};
}


function projectionCensus(){


const f=fixture(4), refs=Array.from({length:5},()=>[]);
for(let a=0;a<5;a++)for(let b=0;b<25;b++){let hit;for(let t=mod(2*b*b,5);t<25;t+=5){let s=f.solve(a,b,t);if(s)hit=s.E.map(y=>mod(y,25));}refs[b%5].push(hit);}
const inv=u=>{let p=V(1),z=u,v;for(let k=3123;k;k>>=1){if(k&1)p=mul(p,z,5);z=mul(z,z,5);}v=mul(p,add(V(2),scale(mul(u,p),-1)));if(!eq(mul(u,v),V(1)))throw Error([u,p,v,mul(u,v)]);return v;};
const cache=new Map(refs.flat().map(u=>[u,inv(u)]));const groups=[];const hist=[];const glob=new Set();const sets=new Map();
for(let b=0;b<5;b++)for(let d=0;d<5;d++){
 const rs=new Set();
 for(const u of refs[b])for(const v of refs[d]){const w=mul(u,cache.get(v));rs.add(w.join());glob.add(w.join());}
 const key=rs.values().next().value.split(',').map(x=>x%5).join(',');
 sets.set(key,(sets.get(key)??0)+1);
 hist.push([b,d,rs.size,key]);groups.push([b,d,[...rs].map(q=>q.split(',').map(Number))]);
}


const encode=(a,m)=>a.reduceRight((z,x)=>z*m+mod(x,m),0);
const xyz=a=>[a[2]-3*a[1]-a[0],a[3]-2*a[1]-4*a[0],a[4]-2*a[1]-2*a[0]].map(x=>mod(x,25));
const img=groups.map(([b,d,A])=>[b,d,A.map(xyz)]);
const H=[];
for(let a=0;a<5;a++)for(let b=0;b<5;b++)for(let c=0;c<5;c++){
 const k=[a,b,c],i=k.findIndex(Boolean);if(i<0||k[i]!==1)continue;
 const xy=z=>z.flatMap((v,j)=>i===j?[]:[mod(v-k[j]*z[i],25)]);
 const whole=new Map(); const mp=new Map(), base=new Map(), reports=new Set(), main=new Set(), diag=new Set();
 for(const [u,v,A] of img){const y=A.map(xy);const a=encode(y[0],5);if(u!==v)base.set(a,(base.get(a)||0)+1); const S=new Set(y.map(x=>encode(x,25)));if(S.size!==25&&u!==v)throw Error([k,u,v,S.size]);for(const z of S)(u===v?diag:main).add(z);for(let j=0;j<y.length;j++){const key=encode(y[j],25);reports.add(key); const collect=whole.get(key)??new Set();collect.add(encode(A[j],25));whole.set(key,collect);}}
 const hist={};for(let S of whole.values())hist[S.size]=(hist[S.size]||0)+1;H.push({k,bases:base.size,maxResidues:Math.max(...base.values()),total:reports.size,diag:diag.size,overlap:[...diag].filter(x=>main.has(x)).length,hist});
}
H.sort((a,b)=>b.total-a.total);if(H.length!==31||H[0].total!==475||H[1].total!==450)throw Error(H);return {best:H[0],next:H[1].total,directions:H.length};
}
console.log(projectionCensus());
```
