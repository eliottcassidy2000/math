/* Geometry adapted from Euclid's quartic Macaulay replay, pinned in the note.
Run with node. These are necessary homogeneous-position tests, not a solution count. */
const text=console.log, mem=new Map(),load=k=>mem.get(k),store=(k,v)=>mem.set(k,v);
/* Exact finite arithmetic replay. Coordinate setup adapted from Littlewood, math/e341142345c693761a57b4d350cccf8ef8844938. See the accompanying proof. Run with node. */


const id=Array.from({length:81},(_,i)=>i), mod=x=>(x%3+3)%3,V=id.map(i=>[0,1,2,3].map(j=>Math.floor(i/3**j)%3)), idx=x=>x.reduce((s,y,j)=>s+mod(y)*3**j,0),sub=(i,j)=>idx(V[i].map((v,k)=>v-V[j][k])),add=(i,j)=>idx(V[i].map((v,k)=>v+V[j][k])),Q=([a,b,c,d])=>mod(a*b+c*c+d*d);
const adj=(i,j)=>i!==j&&Q(V[sub(i,j)])===0;
const plus=([a,b],[c,d])=>[((~(a|b))&c)|(a&(~(c|d)))|(b&d),((~(a|b))&d)|(b&(~(c|d)))|(a&c)];
const neg=([a,b])=>[b,a]; const zero=[0n,0n];
function makePivot(){const p=new Map; const push=row=>{let z=row;while(z[0]||z[1]){let u=z[0]|z[1], b=u&(-u), w=p.get(b);if(z[1]&b)z=neg(z);if(w) z=plus(z,neg(w));else{p.set(b,z);return true;}}return false;};return {p,push};}
const U=id.filter(x=>x!==0&&Q(V[x])===0&&x<sub(0,x));
const Z=id.filter(x=>Q(V[x])!==0&&x<sub(0,x));
const dirs=U.map((u,i)=>({u,i,leading:V[u].findIndex(t=>t),v:V[u]}));
const exps=V, degree=e=>e.reduce((a,b)=>a+b,0);
const evalM=(p,e)=>mod(p.reduce((res,v,i)=>res*v**e[i],1));
const routes=Z.map(w=>U.flatMap(u=>[u,sub(0,u)]).filter(z=>adj(z,w)));
function setup(D){
 const vars=dirs.flatMap(d=>exps.filter(e=>e[d.leading]<=1&&degree(e)<=D).map(e=>({id:d.i,e,degree:degree(e)}))).sort((a,b)=>a.degree-b.degree);
 const bv=vars.map((_,i)=>1n<<BigInt(i));
 const vv=dirs.map(d=>vars.map((x,i)=>x.id===d.i?i:-1).filter(i=>i>=0));
 const lookup=new Map;for(const d of dirs){lookup.set(d.u,[d,1]);lookup.set(sub(0,d.u),[d,2]);}
 const er=id.map(()=>[]);for(const x of id)for(const y of id)if(adj(x,y)){const [d,s]=lookup.get(sub(y,x));const z=s===1?V[x]:V[y],t=mod(z[d.leading]*d.v[d.leading]);const vals=z.map((j,i)=>i===d.leading?t:mod(j-t*d.v[i]));let a=0n,b=0n;for(const j of vv[d.i]){const q=mod(s*evalM(vals,vars[j].e));if(q===1)a|=bv[j];if(q===2)b|=bv[j];}er[x][y]=[a,b];}
 const lin=makePivot();
 for(let g=0;g<Z.length;g++)for(const x of id){const y=add(x,Z[g]);let row=zero;for(const a of routes[g]){const z=add(x,a);row=plus(row,plus(er[x][z],er[z][y]));}lin.push(row);}
 const free=bv.map((b,i)=>lin.p.has(b)?-1:i).filter(i=>i>=0);
 const mono=exps.filter(e=>degree(e)===D+1);
 const deriv=(d,e,em)=>{
   const i=d.leading;
   // (t+1)^exponent derivative at top degree is the original directional derivative.
   // coefficient of t^e[i] transverse e[j] in the derivative after x_i=t*v_i and x_j=y_j+t*v_j.
   // evaluate on the three-point affine coordinate grid and interpolate instead.
   const vals=id.map(z=>{const w=V[z],x=idx(w.map((a,j)=>j===i?w[i]*d.v[i]:a+w[i]*d.v[j]));return mod(evalM(V[add(x,d.u)],em)-evalM(V[x],em));});
   let ans=0;
   for(const z of id){
     let v=vals[z];for(let j=0;j<4;j++){const a=V[z][j],p=e[j];v*=p===0?(a===0?1:0):p===1?(a===1?2:a===2?1:0):(a===0?2:a===1?2:2);}
     ans+=v;
   }
   return mod(ans);
 };
 const hi=free.filter(i=>vars[i].degree===D), gauge=makePivot();
 const gaugeRows=[];
 for(const em of mono){let p=0n,q=0n;hi.forEach((i,j)=>{const {id,e}=vars[i],v=deriv(dirs[id],e,em);if(v===1)p|=1n<<BigInt(j);if(v===2)q|=1n<<BigInt(j);});gauge.push([p,q]);gaugeRows.push([p,q]);}
 const gRank=gauge.p.size, selected=[];
 for(let n=0;n<hi.length;n++)if(gauge.push([1n<<BigInt(n),0n]))selected.push(hi[n]);
 const chart=selected.map(sel=>{const v=vars.map(()=>0);v[sel]=1;for(let i=vars.length-1;i>=0;i--){const row=lin.p.get(bv[i]);if(!row)continue;let acc=0;for(let j=i+1;j<vars.length;j++)if(v[j])acc+=v[j]*((row[0]&bv[j])?1:(row[1]&bv[j])?2:0);v[i]=mod(-acc);}
 let a=0n,b=0n;v.forEach((f,i)=>{if(f===1)a|=bv[i];if(f===2)b|=bv[i];});return [a,b];});
 const ev=(x,y,c)=>{const [a,b]=er[x][y];let r=(a&c[0])|(b&c[1]),s=(a&c[1])|(b&c[0]);let q=0;while(r){r&=r-1n;q++;}while(s){s&=s-1n;q+=2;}return mod(q);};
 const tables=routes.map((rr,g)=>id.map(x=>rr.map(t=>chart.map(c=>mod(ev(x,add(x,t),c)+ev(add(x,t),add(x,Z[g]),c))))));
 return {D,variables:vars.length,rank:lin.p.size,hi:hi.length,gRank,selected,tables,highItems:hi.map(i=>vars[i]),gaugeRows,highIDs:hi,charts:chart.map(c=>id.map(x=>id.map(y=>adj(x,y)?ev(x,y,c):0)))};
}





const A=setup(3), n=A.selected.length;
const mono=V.filter(e=>degree(e)===6);
const pairs=Array.from({length:n},(_,i)=>Array.from({length:n-i},(_,j)=>[i,i+j])).flat();
const P=makePivot(),bs=pairs.map((_,i)=>1n<<BigInt(i));
const coef=(x,k)=>k===0?+(x===0):k===1?([0,2,1][x]):2;
for(let d=0;d<30;d++){
 const qr=id.map(x=>{const row=new Uint8Array(pairs.length);for(const z of A.tables[d][x]){
  pairs.forEach(([j,k],i)=>row[i]=(row[i]+z[j]*z[k]*(j===k?1:2))%3);
 }return row;});
 for(const e of mono) {
 const t=Array(pairs.length).fill(0);
 for(const x of id){const c=mod(V[x].reduce((s,b,j)=>s*coef(b,e[j]),1));if(c)for(let j=0;j<t.length;j++)t[j]=(t[j]+c*qr[x][j])%3;}
 let a=0n,b=0n;t.forEach((v,j)=>{if(v===1)a|=bs[j];if(v===2)b|=bs[j];});P.push([a,b]);
 }
}
function red(P,w){
 while(w[0]||w[1]){const s=w[0]|w[1],b=s&-s,z=P.p.get(b);if(!z)return false;if(w[1]&b)w=neg(w);w=plus(w,neg(z));}
 return true;
}

{

const aa=[...P.p.values()].map(([x,y])=>bs.map(b=>x&b?1:y&b?2:0));
const used=Array(n).fill(0), occurrences=Array(n).fill(0), RR=makePivot(), bits=Array.from({length:n},(_,i)=>1n<<BigInt(i));
function enc(v){let a=0n,b=0n;v.forEach((c,i)=>{if(c===1)a|=bits[i];if(c===2)b|=bits[i]});return [a,b]}
const mats=aa.map(row=>{const M=Array.from({length:n},()=>Array(n).fill(0));pairs.forEach(([i,j],k)=>{if(!row[k])return; M[i][j]=M[j][i]=i===j?row[k]:2*row[k]%3;used[i]=used[j]=1;occurrences[i]++;if(i!==j)occurrences[j]++;});M.forEach(r=>RR.push(enc(r)));return M});

store("cubMats",mats);text({n,topRank:P.p.size,radical:n-RR.p.size});
}
{

const mats=load("cubMats");
const N=mats[0].length;
const pivot=[];
for(const M of mats)for(const row of M){
 const w=row.slice();
 for(let i=0;i<N;i++)if(w[i]){
  const v=w[i]; if(!pivot[i]){pivot[i]=w.map(x=>x*v%3);break;}
  for(let j=i;j<N;j++)w[j]=(w[j]-v*pivot[i][j]+6)%3;
 }
}
const keep=Array.from({length:N},(_,i)=>i).filter(i=>pivot[i]), n=keep.length;
const radical=Array.from({length:N},(_,i)=>i).filter(i=>!pivot[i]).map(f=>{
 const w=Array(N).fill(0);w[f]=1;
 for(let i=N-1;i>=0;i--)if(pivot[i])w[i]=(3-w.slice(i+1).reduce((s,x,j)=>s+x*pivot[i][i+1+j],0)%3)%3;
 return w;
});
const Q0=new Int32Array(n),Q1=new Int32Array(n),A0=Array.from({length:n},()=>new Int32Array(n)),A1=Array.from({length:n},()=>new Int32Array(n));
for(let k=0;k<mats.length;k++)for(let i=0;i<n;i++){
 const M=mats[k],q=M[keep[i]][keep[i]],b=1<<k;
 if(q===1)Q0[i]|=b;if(q===2)Q1[i]|=b;
 for(let j=i+1;j<n;j++){const a=2*M[keep[i]][keep[j]]%3;if(a===1)A0[i][j]|=b;if(a===2)A1[i][j]|=b;}
}
const add0=(a,b,c,d)=>((~(a|b))&c)|(a&(~(c|d)))|(b&d);
const add1=(a,b,c,d)=>((~(a|b))&d)|(b&(~(c|d)))|(a&c);
const P0=new Int32Array(n),P1=new Int32Array(n),X=new Int8Array(n);
let visited=0,nz=0,first=[],stats=Array(n+1).fill(0);
function update(i){for(let j=i+1;j<n;j++){const a=P0[j],b=P1[j],c=A0[i][j],d=A1[i][j];P0[j]=add0(a,b,c,d);P1[j]=add1(a,b,c,d);}}
function rec(i,a,b,on,wt){
 if(i===n){visited++;if((a|b)===0&&on){nz++;stats[wt]++;first.push(Array.from(X));}return;}
 X[i]=0;rec(i+1,a,b,on,wt);
 const ra=add0(a,b,Q0[i],Q1[i]),rb=add1(a,b,Q0[i],Q1[i]),p=P0[i],q=P1[i];
 X[i]=1;update(i);rec(i+1,add0(ra,rb,p,q),add1(ra,rb,p,q),true,wt+1);
 if(on){X[i]=2;update(i);rec(i+1,add0(ra,rb,q,p),add1(ra,rb,q,p),true,wt+1);}
 update(i);
 if(!on)update(i);
}
rec(0,0,0,false,0);
const out={n,keep,radical,visited,nz,first,stats};
store("cubAll",out);text({n,nz,visited});

}
{

const mats=load('cubMats'),radRows=Array(n).fill(null);
for(const M of mats)for(const row of M){
 const w=row.slice();
 for(let i=0;i<n;i++)if(w[i]){
  const v=w[i]; if(!radRows[i]){radRows[i]=w.map(x=>x*v%3);break;}
  for(let j=i;j<n;j++)w[j]=(w[j]-v*radRows[i][j]+6)%3;
 }
}
const Rads=Array.from({length:n},(_,i)=>i).filter(i=>!radRows[i]).map(f=>{
 const w=Array(n).fill(0);w[f]=1;
 for(let i=n-1;i>=0;i--)if(radRows[i])w[i]=(3-w.slice(i+1).reduce((s,x,j)=>s+x*radRows[i][i+1+j],0)%3)%3;
 return w;
});
const B=setup(2),m=B.selected.length,r=Rads.length;
const ps=Array.from({length:r},(_,i)=>Array.from({length:r-i},(_,j)=>[i,i+j])).flat(), 
 E=V.filter(e=>degree(e)===5), T=E.map(e=>V.map(w=>mod(w.reduce((z,x,j)=>z*coef(x,e[j]),1))));
const buf=[];
for(let d=0;d<30;d++){
 const aa=id.map(x=>A.tables[d][x].map(z=>Rads.map(w=>mod(z.reduce((s,v,i)=>s+v*w[i],0)))));
 for(const coeff of T) {
  let L=new Int16Array(r*m),C=new Int16Array(ps.length);
  for(const x of id){const c=coeff[x];if(!c)continue;
   for(let k=0;k<6;k++){const f=aa[x][k],g=B.tables[d][x][k];
    for(let i=0;i<r;i++)if(f[i])for(let j=0;j<m;j++)L[i*m+j]+=2*c*f[i]*g[j];
    for(let i=0;i<ps.length;i++){const [u,v]=ps[i];C[i]+=c*f[u]*f[v]*(u===v?1:2);}
   }
  }
  const row=[Array.from(L,mod),Array.from(C,mod)];if(row.some(x=>x.some(Boolean)))buf.push(row);
 }
}

if(buf.length!==0)throw Error("unexpected radical cross term");text({radicalDegreeFiveRows:buf.length});
}
{
const cs=load("cubAll")??load("cubSolutionsFixed");
const nY=cs.keep.length,nR=cs.radical.length;
const B=setup(2), nQ=B.selected.length, offR=nY*nQ, offC=offR+nY*nR;
const ps=Array.from({length:nY},(_,i)=>Array.from({length:nY-i},(_,j)=>[i,i+j])).flat(), width=offC+ps.length;
const E=V.filter(e=>degree(e)===5), T=E.map(e=>V.map(w=>mod(w.reduce((z,x,j)=>z*coef(x,e[j]),1))));
const ROWS=makePivot(),bits=Array.from({length:width},(_,i)=>1n<<BigInt(i));
for(let d=0;d<30;d++){
 const qq=id.map(x=>{
  const row=new Int16Array(width);
  for(let t=0;t<6;t++){
   const a=A.tables[d][x][t],q=B.tables[d][x][t];
   const y=cs.keep.map(j=>a[j]), r=cs.radical.map(v=>mod(v.reduce((z,c,i)=>z+c*a[i],0)));
   for(let i=0;i<nY;i++)if(y[i]){
     for(let j=0;j<nQ;j++)row[i*nQ+j]+=2*y[i]*q[j];
     for(let j=0;j<nR;j++)row[offR+i*nR+j]+=2*y[i]*r[j];
   }
   for(let j=0;j<ps.length;j++){const [i,k]=ps[j];row[offC+j]+=y[i]*y[k]*(i===k?1:2);}
  }
  return row;
 });
 for(const coeff of T){
   const v=new Int16Array(width);
   for(const x of id){const c=coeff[x];if(c)for(let j=0;j<width;j++)v[j]+=c*qq[x][j];}
   let a=0n,b=0n;for(let j=0;j<width;j++){const t=mod(v[j]);if(t===1)a|=bits[j];if(t===2)b|=bits[j];}
   ROWS.push([a,b]);
 }
}
const buf=[...ROWS.p.values()].map(([a,b])=>Int8Array.from(bits,i=>(a&i)?1:(b&i)?2:0));
store("cubDegree5Rows",buf.map(a=>Array.from(a)));text({width,nY,nR,nQ,rowRank:buf.length});

}
{

const cs=load("cubAll")??load("cubSolutionsFixed"),nY=cs.keep.length,nR=cs.radical.length,nQ=28,offR=nY*nQ,offC=offR+nY*nR,n=nQ+nR;
const ps=Array.from({length:nY},(_,i)=>Array.from({length:nY-i},(_,j)=>[i,i+j])).flat();
const data=load("cubDegree5Rows"),bits=Array.from({length:n+1},(_,i)=>1n<<BigInt(i));
function plus([a,b],[c,d]){return [((~(a|b))&c)|(a&(~(c|d)))|(b&d),((~(a|b))&d)|(b&(~(c|d)))|(a&c)];}
const neg=([a,b])=>[b,a];
const good=[], hist={}, bad=[], compare={};
for(const v of cs.first){
 const pairs=ps.map(([i,j])=>v[i]*v[j]%3),p=new Map();
 for(const d of data) {
  let row=Array(n+1).fill(0);
  for(let j=0;j<nQ;j++)for(let i=0;i<nY;i++)row[j]+=v[i]*d[i*nQ+j];
  for(let j=0;j<nR;j++)for(let i=0;i<nY;i++)row[nQ+j]+=v[i]*d[offR+i*nR+j];
  for(let i=0;i<pairs.length;i++)row[n]+=pairs[i]*d[offC+i];
  let a=0n,b=0n;for(let i=0;i<=n;i++){const t=row[i]%3;if(t===1)a|=bits[i];if(t===2)b|=bits[i];}
  let z=[a,b];while(z[0]||z[1]){const w=z[0]|z[1], j=w&-w;
   if(z[1]&j)z=neg(z);
   if(p.has(j))z=plus(z,neg(p.get(j)));
   else{p.set(j,z);break;}
  }
  if(p.has(bits[n]))break;
 }
 if(!p.has(bits[n])){let rq=0;const low=(1n<<BigInt(nQ))-1n;for(const j of p.keys())if(j&low)rq++; const k=p.size+':'+rq;compare[k]=(compare[k]??0)+1;good.push(v);hist[p.size]=(hist[p.size]??0)+1;}
 else bad.push(v);
}
const result={tested:cs.first.length,good:good.length,bad:bad.length,hist,compare};
store("degree5Result",result);store("degree5Passed",good);text(result);

 const z=load("degree5Result");
 if(z.compare["10:10"]!==40||z.compare["14:14"]!==1080||z.tested!==1120||z.bad!==0||z.hist[10]!==40||z.hist[14]!==1080)throw Error("wrong rank counts");
}
