/* Exact ternary degree-two projection/lift replay. Coordinate setup adapted from Littlewood e341142 and Euclid de25400/acb4184, see companion note. Run with node. */
const text=console.log;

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





const layers=[2,1,0].map(setup), n=layers.reduce((s,x)=>s+x.selected.length,0), top=layers[0].selected.length;
function Bq(L,map){
 const m=map[0].length, t=map.length, mtop=map.filter((_,i)=>i<top).flatMap(a=>a.map((x,j)=>x?j:-1)).reduce((s,k)=>Math.max(s,k),-1)+1;
 const pairs=Array.from({length:m},(_,i)=>Array.from({length:m-i},(_,j)=>[i,i+j])).flat().sort((a,b)=> +(a[1]<mtop)- +(b[1]<mtop)), bits=pairs.map((_,i)=>1n<<BigInt(i)),P=makePivot(),raw=makePivot();
 for(let d=0;d<30;d++)for(const x of id){
   const sums=new Uint8Array(pairs.length);
   for(let j=0;j<6;j++){
    const u=L.flatMap(z=>z.tables[d][x][j]), v=new Uint8Array(m);
    for(let a=0;a<t;a++)if(u[a])for(let l=0;l<m;l++)v[l]+=u[a]*map[a][l];
    for(let k=0;k<m;k++)v[k]%=3;
    for(let k=0;k<pairs.length;k++){const [a,b]=pairs[k];sums[k]=(sums[k]+(a===b?1:2)*v[a]*v[b])%3;}
   }
   let a=0n,b=0n;for(let k=0;k<sums.length;k++){if(sums[k]===1)a|=bits[k];if(sums[k]===2)b|=bits[k];}
   P.push([a,b]);
 }
 pairs.forEach(([a,b],i)=>{if(b<mtop&&P.p.has(bits[i]))raw.push(P.p.get(bits[i]))});
 return {m,mtop,pairs,P,raw,bits};
}
function maca(Q){
 const {pairs,bits,raw,mtop:m}=Q,CS=[];for(let i=0;i<m;i++)for(let j=i;j<m;j++)for(let k=j;k<m;k++)if(i!==k)CS.push([i,j,k]);
 const map=new Map(CS.map((v,i)=>[v.join(),i])),B=Array.from({length:CS.length+m},(_,i)=>1n<<BigInt(i)),P=makePivot(),indices=[];
 for(const [u,v] of raw.p.values()){
  const t=pairs.map((a,i)=>[a,u&bits[i]?1:v&bits[i]?2:0]).filter(a=>a[1]);
  for(let i=0;i<m;i++){let w=zero;for(const [[j,k],c] of t){const a=[i,j,k].sort((a,b)=>a-b),q=B[i===j&&j===k?CS.length+i:map.get(a.join())];w=plus(w,c===1?[q,0n]:[0n,q]);}P.push(w);}
 }
 const R=makePivot();for(let i=0;i<m;i++){const v=P.p.get(B[CS.length+i]);if(!v)continue;let a=0n,b=0n;for(let j=0;j<m;j++){if(v[0]&B[CS.length+j])a|=1n<<BigInt(j);if(v[1]&B[CS.length+j])b|=1n<<BigInt(j);}R.push([a,b]);}
 return {p:R.p,rank:P.p.size,linear:R.p.size};
}
function restrict(m,k,R){
 const bits=Array.from({length:k},(_,i)=>1n<<BigInt(i)),free=bits.map((b,i)=>R.p.has(b)?-1:i).filter(i=>i>=0);
 const D=Array.from({length:m},()=>Array(m-k+free.length).fill(0));free.forEach((i,j)=>D[i][j]=1);for(let i=k;i<m;i++)D[i][free.length+i-k]=1;
 for(let i=k-1;i>=0;i--){const p=R.p.get(bits[i]);if(!p)continue;for(let j=i+1;j<k;j++){const c=p[0]&bits[j]?2:p[1]&bits[j]?1:0;if(c)for(let t=0;t<free.length;t++)D[i][t]=(D[i][t]+c*D[j][t])%3;}}
 return D;
}
let map=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
const mul=(A,B)=>A.map(row=>Array.from({length:B[0].length},(_,j)=>mod(row.reduce((s,v,i)=>s+v*B[i][j],0))));
for(let step=0;step<8;step++){
 const Q=Bq(layers,map),M=maca(Q);
 text({step,total:Q.m,leading:Q.mtop,quad:Q.P.p.size,pure:Q.raw.p.size,cubic:M.rank,linear:M.linear});
 if(!M.linear)break;map=mul(map,restrict(Q.m,Q.mtop,M));if(Q.mtop===M.linear)break;
}


function repr(n){
 const pair=Array.from({length:n+1},(_,i)=>Array.from({length:n+1-i},(_,j)=>[i,i+j])).flat().sort((a,b)=> +(a[1]===n)- +(b[1]===n)||a[0]-b[0]);
 const bits=pair.map((_,i)=>1n<<BigInt(i)), el=new Map(pair.map((v,i)=>[v.join(),bits[i]])),lin=Array.from({length:n+1},(_,i)=>el.get([i,n].join()));
 const bitval=(r,b)=>r[0]&b?1:r[1]&b?2:0;
 const encode=a=>{let lo=0n,hi=0n;for(let i=0;i<a.length;i++){if(a[i]===1)lo|=bits[i];if(a[i]===2)hi|=bits[i]}return [lo,hi]};
 return {n,pair,bits,el,lin,bitval,encode};
}
function reduce(P,F){let n=F.n;const lin=F.lin.slice(0,-1).map(x=>P.p.get(x)),free=lin.map((x,i)=>x?-1:i).filter(x=>x>=0),t=free.length;
 const map=Array.from({length:n+1},()=>new Int16Array(t+1));
 for(let k=0;k<t;k++)map[free[k]][k]=1;map[n][t]=1;
 for(let i=n-1;i>=0;i--)if(lin[i])for(let j=i+1;j<=n;j++){const k=F.bitval(lin[i],F.lin[j]);if(k)for(let z=0;z<=t;z++)map[i][z]=(map[i][z]+(3-k)*map[j][z])%3;}
 const D=repr(t),B=makePivot();
 for(const row of P.p.values()){
  const a=new Int32Array(D.pair.length);
  for(let k=0;k<F.pair.length;k++){const c=F.bitval(row,F.bits[k]);if(!c)continue;const [u,v]=F.pair[k],U=map[u],V=map[v];
   D.pair.forEach(([x,y],i)=>{a[i]+=c*(U[x]*V[y]+(x===y?0:U[y]*V[x]));});}
  B.push(D.encode(Array.from(a,mod)));
 }
 return [B,D,map];
}
function proof(F,P){
 const hist=[];let track=Array.from({length:F.n+1},(_,i)=>Array.from({length:F.n+1},(_,j)=>+(i===j)));
 for(let round=0;round<12;round++){
  if(P.p.has(F.lin.at(-1)))return {closed:"quadratic-constant",n:F.n,hist};
  if(F.lin.slice(0,-1).some(b=>P.p.has(b))){hist.push([F.n,P.p.size,"quadratic affine"]);{const z=reduce(P,F);P=z[0];F=z[1];track=mul(track,z[2]);}continue;}
  const n=F.n, C=[];for(let i=0;i<=n;i++)for(let j=i;j<=n;j++)for(let k=j;k<=n;k++)if(i!==k||i===n)C.push([i,j,k]);
  const pos=new Map(C.map((v,i)=>[v.join(),1n<<BigInt(i)])), M=Array.from({length:n+1},(_,i)=>pos.get([i,n,n].join())), L=makePivot();
  for(const row of P.p.values()){
   const t=F.pair.map((p,i)=>[p,F.bitval(row,F.bits[i])]).filter(([p,c])=>c);
   for(let i=0;i<=n;i++){let out=zero;for(const [[j,k],c] of t){const a=[i,j,k].sort((a,b)=>a-b);const b=j===i&&k===i&&i<n?M[i]:pos.get(a.join());out=plus(out,c===1?[b,0n]:[0n,b]);}L.push(out);}
  }
  let l=M.reduce((s,b)=>s+ +(L.p.has(b)),0);
  hist.push([n,P.p.size,L.p.size,l]);
  if(L.p.has(M[n]))return {closed:"cubic-constant",n,hist};
  if(!l){
   if(n<=11){let count=0,sol=[];const form=[...P.p.values()].map(r=>F.pair.map((p,i)=>[p,F.bitval(r,F.bits[i])]).filter(x=>x[1]));
   for(let a=0;a<3**n;a++){let v=Array.from({length:n+1},(_,i)=>i===n?1:Math.floor(a/3**i)%3);if(form.every(t=>t.reduce((s,[[i,j],c])=>s+c*v[i]*v[j],0)%3===0)){count++;sol.push(track.map(row=>mod(row.reduce((s,c,i)=>s+c*v[i],0))));}}
   return {closed:count?false:"exhaustion",n,hist,count,sol};}
   return {closed:false,n,hist};
  }
  for(const b of M){const r=L.p.get(b);if(!r)continue;let lo=0n,hi=0n;M.forEach((c,i)=>{if(r[0]&c)lo|=F.lin[i];if(r[1]&c)hi|=F.lin[i];});P.push([lo,hi]);}
 }
 return {closed:false,n:F.n,hist};
}
function branch(Q,at){
 const n=Q.mtop-at-1,F=repr(n),P=makePivot();
 for(const row of Q.raw.p.values()){
  let out=zero;for(let i=0;i<Q.pairs.length;i++){const [j,k]=Q.pairs[i];if(j<at||k>=Q.mtop)continue;const c=row[0]&Q.bits[i]?1:row[1]&Q.bits[i]?2:0;if(!c)continue;
   const a=[j===at?n:j-at-1,k===at?n:k-at-1].sort((a,b)=>a-b),b=F.el.get(a.join());out=plus(out,c===1?[b,0n]:[0n,b]);}
  P.push(out);
 }
 return proof(F,P);
}
const Q2=Bq(layers,map);
if(Q2.mtop!==24||Q2.raw.p.size!==174)throw Error("new chart "+Q2.mtop+" "+Q2.raw.p.size);

function lift(Q,v){
 const n=Q.m-Q.mtop,F=repr(n),P=makePivot();
 for(const row of Q.P.p.values()){
  let w=zero;
  Q.pairs.forEach(([j,k],i)=>{
    const co=row[0]&Q.bits[i]?1:row[1]&Q.bits[i]?2:0;if(!co)return;
    const a=j<Q.mtop?n:j-Q.mtop,b=k<Q.mtop?n:k-Q.mtop;
    const c=mod(co*(j<Q.mtop?v[j]:1)*(k<Q.mtop?v[k]:1));if(!c)return;
    const bit=F.el.get([a,b].sort((a,b)=>a-b).join());w=plus(w,c===1?[bit,0n]:[0n,bit]);
  });P.push(w);
 }
 return proof(F,P);
}
const all=[];let survivorCount=0, lifts=0,purePass=0;
for(let i=Q2.mtop-1;i>=0;i--){
 const x=branch(Q2,i),y=[];
 for(const w of (x.sol??[])){const v=[...Array(i).fill(0),1,...w.slice(0,-1)];const okPure=[...Q2.raw.p.values()].every(r=>Q2.pairs.reduce((a,[j,k],i)=>a+(j<Q2.mtop&&k<Q2.mtop?v[j]*v[k]*((r[0]&Q2.bits[i])?1:(r[1]&Q2.bits[i])?2:0):0),0)%3===0);if(okPure)purePass++;const o=lift(Q2,v);if(!o.closed)lifts++;y.push({v,o});}
 survivorCount+=y.length;
 if(!x.closed&&(!x.sol||x.sol.length!==x.count))throw Error("unresolved projective branch "+i); text({i,projected:y.length,certificates:y.map(a=>[a.o.closed,a.o.n])});all.push([i,x,y]);
}
if(survivorCount!==13||lifts!==0)throw Error("unexpected certificate totals");const affine=lift(Q2,Array(Q2.mtop).fill(0)); if(affine.count!==1||affine.sol[0].slice(0,-1).some(Boolean))throw Error('unexpected affine result');text({survivorCount,purePass,lifts,affine});

