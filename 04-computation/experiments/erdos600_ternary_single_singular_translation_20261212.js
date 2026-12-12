/* Exact F3 replay. Chart from Euclid acb4184b366e1e76c51994f0cb881caeda8a3b97; tree, fixed-action and multiplication routines adapted from Shannon 52a7428e0aae7055aaf0fec5fb56ca3cb4fca379. Run with node. */
function makePivot(){const p=new Map; const push=row=>{let z=row;while(z[0]||z[1]){let u=z[0]|z[1], b=u&(-u), w=p.get(b);if(z[1]&b)z=neg(z);if(w) z=plus(z,neg(w));else{p.set(b,z);return true;}}return false;};return {p,push};}

const print=console.log, text=print;

const id=Array.from({length:81},(_,i)=>i), mod=x=>(x%3+3)%3,V=id.map(i=>[0,1,2,3].map(j=>Math.floor(i/3**j)%3)), idx=x=>x.reduce((s,y,j)=>s+mod(y)*3**j,0),sub=(i,j)=>idx(V[i].map((v,k)=>v-V[j][k])),add=(i,j)=>idx(V[i].map((v,k)=>v+V[j][k])),Q=([a,b,c,d])=>mod(a*b+c*c+d*d);
const adj=(i,j)=>i!==j&&Q(V[sub(i,j)])===0;
let n=0, edge=id.map(()=>[]), E=[];for(let x of id)for(let y of id)if(x<y&&adj(x,y)){const p=1n<<BigInt(n++);edge[x][y]=[p,0n];edge[y][x]=[0n,p];E.push([x,y]);}
const plus=([a,b],[c,d])=>[((~(a|b))&c)|(a&(~(c|d)))|(b&d),((~(a|b))&d)|(b&(~(c|d)))|(a&c)];
const neg=([a,b])=>[b,a]; const zero=[0n,0n]; const piv=new Map, R=[];
function push(row){let z=row;while(z[0]||z[1]){let u=z[0]|z[1], p=u&(-u),w=piv.get(p);if(z[1]&p)z=neg(z);if(w) z=plus(z,neg(w));else {piv.set(p,z);R.push(z);return true;}}return false;}
const tri=[];for(let x of id)for(let y of id)if(x<y&&adj(x,y))for(let z of id)if(y<z&&adj(y,z)&&adj(z,x))tri.push(plus(plus(edge[x][y],edge[y][z]),edge[z][x]));
tri.forEach(push); const tr=piv.size;
const moments=[];for(let x of id)for(let y of id)if(x<y&&!adj(x,y)){let row=zero;for(let z of id)if(adj(x,z)&&adj(z,y))row=plus(row,plus(edge[x][z],edge[z][y]));moments.push(row);}
moments.forEach(push);text({edges:n,triangles:tri.length,tr,moments:moments.length,totalRank:piv.size,dim:n-piv.size,dimAfterGauge:n-piv.size-80});

const queue=[0], seen=new Set([0]), parent=Array(81).fill(-1);for(let i=0;i<queue.length;i++)for(const y of id)if(!seen.has(y)&&adj(queue[i],y)){parent[y]=queue[i];push(edge[queue[i]][y]);seen.add(y);queue.push(y);}
const basisEdge=E.map((_,i)=>piv.get(1n<<BigInt(i))),free=E.map((_,i)=>i).filter(i=>!basisEdge[i]),K=free.length;
const toF=new Map(free.map((i,j)=>[i,j])),fb=free.map((_,i)=>1n<<BigInt(i)),eb=E.map((_,i)=>1n<<BigInt(i)), B=E.map(()=>zero), L=id.map(()=>[]);
for(let i=n-1;i>=0;i--)if(toF.has(i))B[i]=[fb[toF.get(i)],0n];else{
 const [p,m]=basisEdge[i];for(let j=i+1;j<n;j++)if(p&eb[j])B[i]=plus(B[i],neg(B[j]));else if(m&eb[j])B[i]=plus(B[i],B[j]);
}
E.forEach(([x,y],i)=>{L[x][y]=B[i];L[y][x]=neg(B[i]);});
const X=id.map(t=>{
 const pot=id.map(()=>zero);
 queue.slice(1).forEach(v=>{const u=parent[v];pot[v]=plus(pot[u],L[add(u,t)][add(v,t)]);});
 return free.map((e,j)=>{const [x,y]=E[e];return plus(plus(L[add(x,t)][add(y,t)],plus(pot[x],neg(pot[y]))),[0n,fb[j]]);});
});

const U=id.filter(j=>j&&j<sub(0,j)), dot=(x,a)=>mod(V[x].reduce((s,c,j)=>s+c*V[a][j],0));
function nullBasis(k,bb){
 const base=bb.map(b=>piv.get(b)), loc=base.map((x,i)=>x?-1:i).filter(x=>x>=0);
 const C=bb.map(()=>new Uint8Array(loc.length));loc.forEach((a,j)=>C[a][j]=1);
 for(let i=k-1;i>=0;i--)if(base[i]){const [p,m]=base[i];
  for(let j=i+1;j<k;j++)if((p|m)&bb[j])for(let t=0;t<loc.length;t++)C[i][t]=(C[i][t]+((p&bb[j])?2:1)*C[j][t])%3;
 }
 return C;
}
function coords([p,m],C){
 const l=new Uint8Array(C[0].length);
 for(let j=0;j<K;j++)if((p|m)&fb[j])for(let t=0;t<l.length;t++)l[t]=(l[t]+((p&fb[j])?1:2)*C[j][t])%3;
 return l;
}
function repPairs(H){
 const out=[];
 for(let x=0;x<81;x++)for(let y=x+1;y<81;y++)if(!adj(x,y)){
  const old=81*x+y;let min=true;for(const t of H){const s=add(x,t),v=add(y,t);if(81*Math.min(s,v)+Math.max(s,v)<old){min=false;break;}}
  if(min)out.push([x,y]);
 }
 return out;
}
function tests(H,C){
 return repPairs(H).map(([x,y])=>{const Ls=id.filter(z=>adj(x,z)&&adj(z,y)).map(z=>plus(L[x][z],L[z][y]));
  if(Ls.length!==6)throw Error("wedge");
  return Ls.slice(1).map(z=>coords(plus(z,neg(Ls[0])),C));
 }).filter(L=>L.some(l=>l.some(x=>x)));
}
function census(C,T){
 let survivors=0;const k=C[0].length, m=3**k,v=new Uint8Array(k);
 for(let s=1;s<m;s++){
  for(let i=0;i<k;i++){if(++v[i]<3)break;v[i]=0;}
  let ok=true;
  for(const L of T){
   let ct=0,mark=0;
   for(const l of L){let z=0;for(let j=0;j<k;j++)z+=l[j]*v[j];z%=3;
    if(z){if(!mark||z===mark){mark=z;ct++;}else {ok=false;break;}}
   }
   if(!ok|| (ct!==0&&ct!==3)){ok=false;break;}
  }
  if(ok)survivors++;
 }
 return survivors;
}

function buildQ(G,k){
 const I=[],B=[];for(let i=0;i<k;i++)for(let j=i;j<k;j++){I.push([i,j]);B.push(1n<<BigInt(B.length));}piv.clear();
 for(const L of G){let p=0n,m=0n;I.forEach(([i,j],v)=>{let z=0;for(const l of L)z+=l[i]*l[j];z=z*(i===j?1:2)%3;if(z===1)p|=B[v];if(z===2)m|=B[v];});push([p,m]);}
 return {basis:[...piv.values()],I,B};
}
function cubic(k,G){
 const {basis,I,B}=buildQ(G,k),lookup=new Map(B.map((b,i)=>[b,i]));
 const index=new Map,cb=[];const code=(a,b,c)=>a*k*k+b*k+c;
 function add(a,b,c){index.set(code(a,b,c),cb.length);cb.push(1n<<BigInt(cb.length));}
 for(let i=0;i<k;i++)for(let j=i;j<k;j++)for(let l=j;l<k;l++)if(i!==l)add(i,j,l);
 const end=cb.length;for(let i=0;i<k;i++)add(i,i,i);
 const target=Array.from({length:k},(_,i)=>I.map(([a,b])=>cb[index.get(code(Math.min(a,i),a+b+i-Math.min(a,i)-Math.max(b,i),Math.max(b,i)))]));
 const unpack=(x)=>{const a=[];while(x){const q=x&(-x);a.push(lookup.get(q));x^=q;}return a;};
 const L=basis.map(([a,b])=>[unpack(a),unpack(b)]);piv.clear();
 for(const [A,B] of L)for(let i=0;i<k;i++){let a=0n,b=0n;for(const j of A)a|=target[i][j];for(const j of B)b|=target[i][j];push([a,b]);}
 const out=[];for(let i=end;i<cb.length;i++)if(piv.has(cb[i]))out.push(piv.get(cb[i]).map(x=>x>>BigInt(end)));
 return {k,quadratic:basis.length,cubic:piv.size,out};
}
function subst(G,C){return G.map(rows=>rows.map(a=>Uint8Array.from({length:C[0].length},(_,t)=>a.reduce((s,x,i)=>s+x*C[i][t],0)%3))).filter(rows=>rows.some(v=>v.some(y=>y)));}
function run(h){
 const H=[0,h,sub(0,h)];piv.clear();for(const t of H)X[t].forEach(push);
 let C=nullBasis(K,fb),G=tests(H,C);
 for(let j=0;j<8;j++){
  const m=cubic(C[0].length,G);print({h,j,k:m.k,quadratic:m.quadratic,cubic:m.cubic,newLinear:m.out.length});
  if(!m.out.length||m.out.length===m.k)return {k:m.k,G};
  piv.clear();m.out.forEach(push);C=nullBasis(m.k,Array.from({length:m.k},(_,i)=>1n<<BigInt(i)));G=subst(G,C);
 }
}


const U0=U.filter(i=>Q(V[i])===0);
const Z=id.filter(x=>Q(V[x])!==0&&x<sub(0,x));
const dirs=U0.map((u,i)=>({u,i,leading:V[u].findIndex(t=>t),v:V[u]}));
const exps=V, degree=e=>e.reduce((a,b)=>a+b,0);
const evalM=(p,e)=>mod(p.reduce((res,v,i)=>res*v**e[i],1));
const chartRoutes=Z.map(w=>U0.flatMap(u=>[u,sub(0,u)]).filter(z=>adj(z,w)));
function setup(D){
 const vars=dirs.flatMap(d=>exps.filter(e=>e[d.leading]<=1&&degree(e)<=D).map(e=>({id:d.i,e,degree:degree(e)}))).sort((a,b)=>a.degree-b.degree);
 const bv=vars.map((_,i)=>1n<<BigInt(i));
 const vv=dirs.map(d=>vars.map((x,i)=>x.id===d.i?i:-1).filter(i=>i>=0));
 const lookup=new Map;for(const d of dirs){lookup.set(d.u,[d,1]);lookup.set(sub(0,d.u),[d,2]);}
 const er=id.map(()=>[]);for(const x of id)for(const y of id)if(adj(x,y)){const [d,s]=lookup.get(sub(y,x));const z=s===1?V[x]:V[y],t=mod(z[d.leading]*d.v[d.leading]);const vals=z.map((j,i)=>i===d.leading?t:mod(j-t*d.v[i]));let a=0n,b=0n;for(const j of vv[d.i]){const q=mod(s*evalM(vals,vars[j].e));if(q===1)a|=bv[j];if(q===2)b|=bv[j];}er[x][y]=[a,b];}
 const lin=makePivot();
 for(let g=0;g<Z.length;g++)for(const x of id){const y=add(x,Z[g]);let row=zero;for(const a of chartRoutes[g]){const z=add(x,a);row=plus(row,plus(er[x][z],er[z][y]));}lin.push(row);}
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
 const tables=chartRoutes.map((rr,g)=>id.map(x=>rr.map(t=>chart.map(c=>mod(ev(x,add(x,t),c)+ev(add(x,t),add(x,Z[g]),c))))));
 return {D,variables:vars.length,rank:lin.p.size,hi:hi.length,gRank,selected,tables,highItems:hi.map(i=>vars[i]),gaugeRows,highIDs:hi,charts:chart.map(c=>id.map(x=>id.map(y=>adj(x,y)?ev(x,y,c):0)))};
}






const charts=[2,1,0].flatMap(d=>setup(d).charts), k=charts.length;const normalized=charts.map(S=>{
 const t=Array(81).fill(0);queue.slice(1).forEach(v=>{const u=parent[v];t[v]=mod(t[u]+S[u][v]);});
 return free.map(e=>{const [i,j]=E[e];return mod(S[i][j]+t[i]-t[j]);});
});
const basebits=Array.from({length:k},(_,i)=>1n<<BigInt(i));
piv.clear();
for(const row of X[1]){
 let u=0n,v=0n;for(let i=0;i<k;i++){
 let z=0;for(let j=0;j<K;j++){const bit=fb[j];if(row[0]&bit)z+=normalized[i][j];if(row[1]&bit)z+=2*normalized[i][j];}
 z%=3;if(z===1)u|=basebits[i];if(z===2)v|=basebits[i];
 }push([u,v]);
}
let C=nullBasis(k,basebits);
let G=repPairs([0,1,2]).map(([x,y])=>{
 const L=id.filter(z=>adj(x,z)&&adj(z,y)).map(z=>charts.map(S=>mod(S[x][z]+S[z][y])));
 const D=L.slice(1).map(a=>a.map((v,i)=>mod(v-L[0][i])));return D;
}).filter(rows=>rows.some(r=>r.some(v=>v)));
G=subst(G,C);if(C[0].length!==30||G.length!==810)throw Error('initial chart');print({start:C[0].length,tests:G.length});
const expected=[[30,180,4295,5],[25,145,2580,8],[17,69,848,9],[8,11,70,0]];
for(let j=0;j<8;j++){
 const m=cubic(G[0][0].length,G);
 if(JSON.stringify([m.k,m.quadratic,m.cubic,m.out.length])!==JSON.stringify(expected[j]))throw Error('rank sequence');print({j,k:m.k,q:m.quadratic,cr:m.cubic,lin:m.out.length});
 if(!m.out.length||m.out.length===m.k)break;
 piv.clear();m.out.forEach(push);C=nullBasis(m.k,Array.from({length:m.k},(_,i)=>1n<<BigInt(i)));G=subst(G,C);
}
const n0=G[0][0].length;if(n0!==8)throw Error('final chart');const survivors=census([Array(n0).fill(0)],G);if(survivors!==0)throw Error('nonzero survivor');print({checked:3**n0-1,survivors});
