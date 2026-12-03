"use strict";

function audit(n) {
 const P=[], id=Array.from({length:n},()=>Array(n));
 for(let i=0;i<n;i++)for(let j=i+2;j<n;j++){id[i][j]=P.length;P.push([i,j]);}
 const m=P.length,N=1<<m,full=N-1,tau=P.map(([i,j])=>id[n-1-j][n-1-i]);
 const refl=x=>tau.reduce((s,j,i)=>s|(((x>>i)&1)<<j),0);
 const cls=new Int32Array(N).fill(-1), C=[], cyc=[];
 function rows(x){let a=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(j===i+1||((x>>id[i][j])&1))a[i]|=1<<j;else a[j]|=1<<i;}return a;}
 for(let x=0;x<N;x++)if(cls[x]<0){let a=rows(x),p=[],k=C.length,g=0;
 function dfs(used){if(p.length===n){let y=0;for(let i=0;i<m;i++){let [j,l]=P[i];y|=((a[p[j]]>>p[l])&1)<<i;}if(cls[y]===-1){cls[y]=k;g++;}else if(cls[y]!==k)throw Error('group');return;}
 let bits=used? a[p.at(-1)]&~used:(1<<n)-1;
 while(bits){let b=bits&-bits;bits^=b;p.push(31-Math.clz32(b));dfs(used|b);p.pop();}}
 dfs(0);C.push(x);let t=n*(n-1)*(n-2)/6;for(let row of a){let d=0;for(;row;row&=row-1)d++;t-=d*(d-1)/2;}cyc.push(t);}

 const deg=Array(n).fill(0);
 for(const [i,j] of P){deg[i]++;deg[j]++;}
 function voltage(x){let r=deg.map(y=>-y);for(let i=0;i<m;i++){let [a,b]=P[i];r[x>>i&1?a:b]+=2;}return r;}
 function positive(r){return r.find(v=>v!==0)>0;}
 const nc=C.map((x,i)=>Math.min(i,cls[refl(x)]));
 const groups=new Map();
 for(let x=0;x<N;x++){
  const orbit=[...new Set([x,x^full,refl(x),refl(x)^full])];
  if(x!==Math.min(...orbit))continue;
  const p=orbit.map(t=>[t,voltage(t)]).filter(([,r])=>positive(r)).sort((a,b)=>a[1].join(',').localeCompare(b[1].join(','))||a[0]-b[0]);
  const [y,v]=p[0],r=v.join(','),rev=v.slice().reverse(),blue=orbit.length===2;
  let type=blue?'blue':r===rev.join(',')?'pal':r===rev.map(a=>-a).join(',')?'anti':'gen';
  let key=type+':'+r; const z=groups.get(key)||[];
  z.push({y,a:nc[cls[y]],b:nc[cls[y^full]],maskA:C[nc[cls[y]]],maskB:C[nc[cls[y^full]]]});groups.set(key,z);
 }
 const tests=[];
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)if(P[i].some(v=>P[j].includes(v))){
  let [s,t]=[tau[i],tau[j]].sort((a,b)=>a-b);
  tests.push([i,j,s,t]);
 }
 const meas=(x,[i,j,s,t])=>(((x>>i)^(x>>j))&1)+2*(((x>>s)^(x>>t))&1);
 const allValues=Array.from({length:N},(_,x)=>tests.map(t=>meas(x,t)));
 const h=(a,b)=>[Math.min(a,b),Math.max(a,b)].join(':');
 let blind={},sizes={},failure={},nsectors={},oblig=new Map(),examples={};
 const T=(a,b)=>a===b?'':a<b?a+';'+b:b+';'+a;
 for(const [key,L] of groups){
  const type=key.split(':')[0];sizes[type]=(sizes[type]||0)+L.length;
  let bad=0;
  for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++){
   const A=L[i],B=L[j];
   const orig=T(h(A.a,A.b),h(B.a,B.b))||h(A.a,A.b);
   const cross=T(h(A.a,B.b),h(B.a,A.b))||h(A.a,B.b);
   const pal=T(h(A.a,B.a),h(A.b,B.b))||h(A.a,B.a);
   if(orig===cross&&(type!=='pal'||orig===pal))continue;
   if(type!=='pal'&&(A.a===B.a||A.b===B.b))continue;
   bad++; if(!examples[type])examples[type]={key,A,B};
   let mask=0n,direct=0n,mirror=0n;
   for(let p=0;p<tests.length;p++){
    const a=allValues[A.y][p],b=allValues[B.y][p],c=((b&1)<<1)|(b>>1),flag=1n<<BigInt(p);
    if((a&1)+(a>>1)!==(b&1)+(b>>1))mask|=flag;
    if(a!==b)direct|=flag;if(a!==c)mirror|=flag;
   }
   if(!mask)blind[type]=(blind[type]||0)+1;
   for(let h of [direct,mirror]){
    if(!h)throw Error('paired full wedge words fail');const prev=oblig.get(h)||new Set();prev.add(type);oblig.set(h,prev);
   }
  }
  if(bad){failure[type]=(failure[type]||0)+bad;nsectors[type]=(nsectors[type]||0)+1;}
 }
 const O=[...oblig.keys()];
 const pack=O.map(a=>tests.map((_,i)=>((a>>BigInt(i))&1n)?i:-1).filter(i=>i>=0));
 const cover=tests.map((_,t)=>pack.reduce((bits,L,i)=>L.includes(t)?bits|(1n<<BigInt(i)):bits,0n));
 const target=(1n<<BigInt(O.length))-1n;
 const hc=[0,1,1,2,1,2,2,3,1,2,2,3,2,3,3,4];
 function pop(b){let k=0;const s=b.toString(16);for(let i=0;i<s.length;i++)k+=hc[parseInt(s[i],16)];return k;}
 let best=[],u=target;
 while(u){let k=-1,g=0;for(let i=0;i<cover.length;i++){const l=pop(u&cover[i]);if(l>g){g=l;k=i;}}if(k<0)throw Error('uncovered');best.push(k);u&=~cover[k];}
 const memo=new Map();let visits=0,capped=false;
 function searchPanel(u,sel){
  if(!u){if(sel.length<best.length)best=sel;return;}
  if(sel.length>=best.length-1)return;if(++visits>120000){capped=true;return;}
  const b=memo.get(u);if(b!==undefined&&b<=sel.length)return;memo.set(u,sel.length);
  const gains=cover.map(v=>pop(v&u));
  if(sel.length+Math.ceil(pop(u)/Math.max(...gains))>=best.length)return;
  let k=-1;for(let i=0;i<pack.length;i++)if((u>>BigInt(i)&1n)&&(k<0||pack[i].length<pack[k].length))k=i;
  for(let j of pack[k].slice().sort((a,b)=>gains[b]-gains[a]))searchPanel(u&~cover[j],[...sel,j]);
 }
 if(n<=7)searchPanel(target,[]);
 return {n,orbitCounts:sizes,blind,badPairs:failure,ambiguousSectors:nsectors,examples,requirements:O.length,panel:best.map(i=>tests[i].slice(0,2).map(j=>P[j])),visits,certified:n<=7&&!capped};
}

function five(){
const n=5,P=[],Q=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){Q.push([i,j]);if(j>=i+2)P.push([i,j]);}
const perms=[];function rec(a){if(a.length===n){perms.push(a);return;}for(let i=0;i<n;i++)if(!a.includes(i))rec([...a,i]);}rec([]);
const arr=x=>{const T=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(j===i+1||(x>>P.findIndex(([a,b])=>a===i&&b===j)&1))T[i]|=1<<j;else T[j]|=1<<i;return T;};
const canonical=(T,rev=false)=>Math.min(...perms.map(p=>Q.reduce((k,[i,j],b)=>k|((((T[p[i]]>>p[j])&1)^rev)<<b),0)));
const bits=(T,i,j)=>T[i]>>j&1;
const c3=T=>{let r=0;for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)if(bits(T,a,b)===bits(T,b,c)&&bits(T,a,b)!==bits(T,a,c))r++;return r;};
const c4=T=>{let r=0;for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)for(let d=c+1;d<n;d++)for(let q of [[a,b,c,d],[a,b,d,c],[a,c,b,d],[a,c,d,b],[a,d,b,c],[a,d,c,b]])if(q.every((v,i)=>bits(T,v,q[(i+1)%4])))r++;return r;};
const R=x=>P.reduce((s,[i,j],b)=>s|(((x>>P.findIndex(([a,c])=>a===n-1-j&&c===n-1-i))&1)<<b),0);
const voltage=x=>Array.from({length:n},(_,i)=>P.reduce((s,[a,b],k)=>s+(+(i===a)-+(i===b))*((x>>k&1)?1:-1),0));
const data=Array.from({length:64},(_,x)=>{const A=arr(x),B=arr(x^63);return {x,A:canonical(A),B:canonical(B),revA:canonical(A,true),revB:canonical(B,true),rho:R(x),symmetric:R(x)===x,r:voltage(x),cycs:[[c3(A),c4(A)],[c3(B),c4(B)]],hp:perms.filter(p=>p.slice(1).every((v,i)=>bits(A,p[i],v))).length};});
return data;
}
function projectedMoments(n){
 const E=[], id=Array.from({length:n},()=>Array(n).fill(-1));
 for(let i=0;i<n;i++)for(let j=i+2;j<n;j++){id[i][j]=id[j][i]=E.length;E.push([i,j]);}
 const re=E.map(([i,j])=>id[n-1-i][n-1-j]);
 const cubic=[];
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)for(let d=c+1;d<n;d++)
 for(let W of [[a,b,c,d],[a,b,d,c],[a,c,b,d]]){
  let f=[],k=0;for(let i=0;i<4;i++){const u=W[i],v=W[(i+1)%4];if(u>v)k++;if(id[u][v]>=0)f.push(id[u][v]);}
  if(f.length===3)cubic.push([f,k%2?1:-1]);
 }
 if(cubic.length!==(n-3)*(n*n-7*n+13))throw Error('template count');
 function p(blue){
  const g=new Map(),h=new Map();
  const add=(M,F,c)=>{let q=new Set();for(let i of F){if(blue)i=Math.min(i,re[i]);if(q.has(i))q.delete(i);else q.add(i);}
   const k=[...q].sort((a,b)=>a-b).join(',');if(c)M.set(k,(M.get(k)||0)+c);};
  for(let i=0;i<E.length;i++){const [u,v]=E[i],s=+(u===0)+ +(v===n-1);add(g,[i],s);add(h,[i],(n-3)*s+(v-u===3?1:0));}
  for(let [F,c] of cubic)add(h,F,c);
  return {v3:[...g.values()].reduce((a,x)=>a+x*x,0)/4,cov:[...g].reduce((a,[k,x])=>a+x*(h.get(k)||0),0)/8,v4:[...h.values()].reduce((a,x)=>a+x*x,0)/16,
   lin3:[...g],lin4:[...h].filter(([k,v])=>!k.includes(',')&&v),
   cub:[...h].filter(([k,v])=>k.includes(',')&&v).reduce((a,[k,x])=>a+x*x,0)};
 }
 return [n,p(false),p(true)];
}
function directMoments(n){
 const pairs=[], ix=Array.from({length:n},()=>Array(n).fill(-1));
 for(let i=0;i<n;i++)for(let j=i+2;j<n;j++){ix[i][j]=ix[j][i]=pairs.length;pairs.push([i,j]);}
 const N=1<<pairs.length,all=N-1;
 const orbit=pairs.map(([i,j])=>ix[n-1-i][n-1-j]);
 const templates=[];
 function add(v,k){let mask=0,h=0;
 for(let i=0;i<v.length;i++){
  let p=v[i],q=v[(i+1)%v.length],j=ix[p][q];if(j<0){if(p>q)return;}else{mask|=1<<j;if(p<q)h|=1<<j;}
 }
 templates.push([mask,h,k]);
 }
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++){
  add([a,b,c],0);add([a,c,b],0);for(let d=c+1;d<n;d++)for(const v of [[a,b,c,d],[a,b,d,c],[a,c,b,d],[a,c,d,b],[a,d,b,c],[a,d,c,b]])add(v,1);
 }
 const S=Array.from({length:2},()=>[0,0,0,0]);
 for(let x=0;x<N;x++){
  const g=[0,0];for(let [b,s,k] of templates){
   if((x&b)===s)g[k]--;if(((x^all)&b)===s)g[k]++;
  }
  const blue=pairs.every((_,j)=>(x>>j&1)===(x>>orbit[j]&1));
  for(let i=0;i<1+Number(blue);i++){S[i][0]++;S[i][1]+=g[0]*g[0];S[i][2]+=g[0]*g[1];S[i][3]+=g[1]*g[1];}
 }
 const p=projectedMoments(n);return S.map(([N,a,b,c],k)=>{
  const answer=[a/N,b/N,c/N],q=p[k+1];if(answer.join()!==[q.v3,q.cov,q.v4].join())throw Error('direct moments disagreement '+n);
  if(!k&&answer.join()!==[(n-1)/2,n>=4?(n-2)**2/4:0,3*(n-3)*(n*n-5*n+8)/16].join())throw Error('closed form disagreement');
  return [N,...answer];
 });
}
const expect=[0,0,2,3,7], rows=[3,4,5,6,7].map(n=>({arrangement:audit(n),moments:directMoments(n)}));
for(let i=0;i<rows.length;i++)if(!rows[i].arrangement.certified||rows[i].arrangement.panel.length!==expect[i])throw Error('minimum');
if(rows[2].arrangement.blind.gen!==1||Object.values(rows[4].arrangement.blind).reduce((a,b)=>a+b)!==303)throw Error('marginal blindness');
const data=five(), a=data[3], b=data[21], c=data[6], d=data[35];
if([a.A,a.B,b.A,b.B].join()!=='10,9,8,41'||a.r.join()!==data[60].r.map(x=>-x).join()||c.r.join()!==d.r.join()||(c.x^d.x)!==37)throw Error('witness');
console.log(JSON.stringify({witnesses:[3,60,21,38,6,35].map(x=>data[x]),rows},null,2));
