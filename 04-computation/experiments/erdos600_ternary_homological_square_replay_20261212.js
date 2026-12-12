/* Coordinate chart adapted from Euclid acb4184b366e1e76c51994f0cb881caeda8a3b97; homology and tests below are independent steps. Run with node. */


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





const words=Array.from({length:81},(_,j)=>1n<<BigInt(j));
const bitsToArray=(p)=>words.map(b=>p[0]&b?1:p[1]&b?2:0);
const toBits=(x)=>{let a=0n,b=0n;x.forEach((z,i)=>{if(z===1)a|=words[i];if(z===2)b|=words[i];});return [a,b];};
const TP=makePivot(), SP=makePivot();
for(let i=0;i<81;i++){const r=toBits(id.map(j=>i===j||adj(i,j)?1:0));TP.push(r);SP.push(r);}
const H=[];
for(let i=0;i<81;i++)if(!TP.p.has(words[i])){
 const x=Array(81).fill(0);x[i]=1;
 for(let j=80;j>=0;j--)if(TP.p.has(words[j])){const p=bitsToArray(TP.p.get(words[j]));let a=0;for(let k=j+1;k<81;k++)a+=p[k]*x[k];x[j]=mod(-a);}
 if(SP.push(toBits(x)))H.push(x);
}
const absTerms=H.map(v=>v.map((a,i)=>[i,a]).filter(x=>x[1]));
function makeD(d){
 const X=Array.from({length:d+1},(_,i)=>setup(i)).flatMap(s=>s.charts);
 const Y=X.map(S=>absTerms.map(h=>id.map(i=>mod(h.reduce((a,[j,c])=>a+S[i][j]*c,0)))));
 const p=makePivot(),b=Array.from({length:H.length*(H.length-1)/2},(_,i)=>1n<<BigInt(i));
 for(const S of Y){let u=0n,v=0n,t=0;for(let i=0;i<H.length;i++)for(let j=i+1;j<H.length;j++){const a=mod(absTerms[i].reduce((s,[k,c])=>s+c*S[j][k],0));if(a===1)u|=b[t];if(a===2)v|=b[t];t++;}p.push([u,v]);}
 return {d, Y, linear:p.p.size};
}
function ranks(d){
 const {Y,linear}=makeD(d);
 const n=Y.length, dim=H.length, pairs=Array.from({length:n},(_,i)=>Array.from({length:n-i},(_,j)=>[i,i+j])).flat(), N=pairs.length;
 const Z=Y.map(v=>v.map(w=>Int8Array.from(w,x=>x===2?-1:x)));
 const b=Array.from({length:N},(_,i)=>1n<<BigInt(i)), P=makePivot();
 for(let i=0;i<dim;i++)for(let j=i;j<dim;j++){
  let a=0n,c=0n;
  for(let t=0;t<N;t++){
   const [u,v]=pairs[t], L=Z[u][i],R=Z[v][j],S=Z[v][i],T=Z[u][j];let z=0;
   if(u===v){for(let g=0;g<81;g++)z+=L[g]*R[g];}
   else{for(let g=0;g<81;g++)z+=L[g]*R[g]+S[g]*T[g];}
   z=mod(z);if(z===1)a|=b[t];if(z===2)c|=b[t];
  }
  P.push([a,c]);
 }
 return [d,n,H.length,linear,P.p.size];
}

const expected=[[0,2,43,2,0],[1,16,43,16,1],[2,44,43,44,108],[3,67,43,67,515]];
for(let d=0;d<=3;d++){
 const r=ranks(d);
 if(JSON.stringify(r)!==JSON.stringify(expected[d]))throw Error(JSON.stringify(r));
 console.log(r);
}
