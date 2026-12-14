// Exact mixed-plane checksum with a trusted seven-cell suffix chart.
const P=[];
for(let p=2;p<=1100;p++) if(!P.some(q=>q*q<=p&&p%q===0))P.push(p);
function shapes(){
 const ps=P.filter(p=>3<=p&&p<=89), full=ps.map(p=>(1n<<BigInt(p))-1n);
 const bits=ps.map(p=>Array.from({length:p},(_,i)=>1n<<BigInt(i)));
 const mask=ps.map(()=>1n), word=[0], count=[], out={56:[],57:[],58:[],59:[],60:[]};
 let nodes=0;
 function go(s,last){
  nodes++; const n=word.length;count[n]=(count[n]??0)+1;if(out[n])out[n].push(word.slice());
  if(n>=89)return;
  outer:for(let d=2;d<=14;d+=2){if(last!==null&&Math.abs(d-last)%3!==2)continue;const a=s+d,undo=[];
   for(let j=0;j<ps.length;j++){
    const u=mask[j]|bits[j][a%ps[j]];
    if(u===full[j]){for(let [k,v] of undo)mask[k]=v;continue outer;}
    if(u!==mask[j]){undo.push([j,mask[j]]);mask[j]=u;}
   }
   word.push(a);go(a,d);word.pop();for(let [j,v] of undo)mask[j]=v;
  }
 }
 go(0,null);
 if(nodes!==3051626||out[59].length!==18||out[60].length!==2||count.length!==61)throw Error("shape census");
 return out;
}



function haz(S,n,k,d,j){
 const G=S[n].map(w=>w.slice(1).map((x,i)=>(x-w[i])/2));
 let T=G.map(g=>g.map(x=>x&1));for(let l=0;l<d;l++)T=T.map(r=>r.slice(1).map((x,i)=>x^r[i]));
 const R=G.map(g=>{let H=g.slice(0,-1),edge=[],D=H.slice();while(D.length){edge.push(D.at(-1));D=D.slice(1).map((x,i)=>Math.abs(x-D[i]));}while(edge.length&&edge.at(-1)<2)edge.pop();let r=edge.reduce((r,x)=>Math.max(x,r-x),0),f=x=>edge.reduce((r,b)=>Math.abs(r-b),x),p=f(g.at(-1)),M=0;for(let a=1;a<g.at(-1);a++)if(r&&p<r&&f(a)>=r)M|=1<<a;return [+(r>0&&p>=r),M,p,r];});
 const F=new Map;T.forEach((r,i)=>{let z=r.slice(j,j+k).join('');if(!F.has(z))F.set(z,[]);F.get(z).push(i);});
 const pairs=[...F.values()].flatMap(f=>f.flatMap((a,i)=>f.slice(i+1).map(b=>[a,b])));
 return {G,T,R,pairs};
}

const S=shapes(), out={};
function advance(Q,b){return [Math.max(b,Q[0]-b),...Q.slice(1).map(x=>Math.abs(x-b))];}
function init(g){let H=g.slice(0,-1),V=[0,...Array.from({length:g.at(-1)},(_,i)=>i+1)],W=V;
 while(H.length){
  const q=H.at(-1);V=advance(V,q);if(q>=2)W=V;
  H=H.slice(1).map((x,i)=>Math.abs(x-H[i]));
 }return {g:g.at(-1),V,W};
}
function read(z){
 const {g,W}=z, R=W[0], p=W[g], b=+(R>0&&p>=R), M=R&&!b?W.slice(1,g).reduce((m,x,i)=>m|((x>=R)<<(i+1)),0):0;
 return [b,M];
}
function step(z,b){const V=advance(z.V,b);return {g:z.g,V,W:b>=2?V:z.W};}
function first(A,B,part,M){
 const Q=[[A,B,[]]], seen=new Set;
 for(let i=0;i<Q.length;i++){
  const [a,b,w]=Q[i], x=read(a),y=read(b);
  if(part<2?x[part]!==y[part]:x.join()!==y.join())return w;
  const q=[a.V,a.W,b.V,b.W].join('|');if(seen.has(q))continue;seen.add(q);
  for(let s=0;s<=M;s++)Q.push([step(a,s),step(b,s),[...w,s]]);
 }
 return null;
}

const pass=(g,y)=>{const a=[0,2*y];for(const x of g)a.push(a.at(-1)+2*x);
 return P.filter(p=>p<=a.length).every(p=>new Set(a.map(x=>x%p)).size<p);};

const {G,R,pairs}=haz(S,58,7,44,3), Z=G.map(init), L=G.map(g=>{let H=g.slice(0,-1),out=[];while(H.length){out.push(H[0]);H=H.slice(1).map((x,i)=>Math.abs(x-H[i]));}return out;});
const sum=a=>a.reduce((x,y)=>x+y,0), B=7+Math.max(...L.map(sum));
const family={suffix:[],left:[],full:[],cap:[],wheel:[],wheelplus:[],edge:[]};
const details=[];
for(const [a,b] of pairs){
 const diff=G[a].flatMap((v,i)=>[0,1,2].flatMap(j=>((v^G[b][i])>>j&1)?[3*i+j]:[]));
 const q={a,b,diff,ys:[],wheels:[],suffix:R[a].slice(0,2).join()!==R[b].slice(0,2).join(),commonEdge:first(Z[a],Z[b],2,7)};
 for(let y=1;y<=B;y++){
  const X=read(step(Z[a],L[a].reduce((x,b)=>Math.abs(x-b),y))),Y=read(step(Z[b],L[b].reduce((x,b)=>Math.abs(x-b),y)));
  if(X.join()!==Y.join()){
   q.ys.push(y);
   if(pass(G[a],y)&&pass(G[b],y))q.wheels.push(y);
   // Beyond B the outputs are stationary and there are arbitrarily large joint admissible y.
   if(y===B)q.wheels.push("large");
  }
 }
 if(q.suffix)family.suffix.push(q);
 if(q.ys.length)family.left.push(q);
 if(q.ys.length||q.suffix)family.full.push(q);
 if(q.wheels.some(y=>typeof y==="number"&&y<=7))family.cap.push(q);
 if(q.wheels.length)family.wheel.push(q);
 if(q.wheels.length||q.suffix)family.wheelplus.push(q);
 if(q.commonEdge)family.edge.push(q);
 details.push(q);
}

const Out={};
const tap=(a,i)=>G[a][i/3|0]>>(i%3)&1;
function solve(E,erasure,linear,limit=7){
 const n=E.length, target=(1<<n)-1;
 const C=Array.from({length:171},(_,i)=>E.reduce((z,q,k)=>z|((tap(q.a,i)^tap(q.b,i))<<k),0));
 const avail=C.flatMap((v,i)=>(v||!linear)?[i]:[]);
 const signs=E.map(q=>q.diff), forced=[...new Set(signs.filter(q=>q.length===erasure+1).flat())].sort((a,b)=>a-b);
 if(signs.some(a=>a.length<=erasure))return {forced,impossible:'distance'};
 function check(K){
  if(linear){
   let v=new Uint32Array(20);
   for(const i of K){let x=C[i];while(x){const q=31-Math.clz32(x);if(!v[q]){v[q]=x;break;}x^=v[q];}}
   let x=target;while(x){const q=31-Math.clz32(x);if(!v[q])return false;x^=v[q];}return true;
  }
  const A=Array.from({length:1<<K.length},()=>[]);for(const {a,b} of E){
   let x=0,y=0;for(const i of K){x=2*x+tap(a,i);y=2*y+tap(b,i);}
   if(x===y)return false;A[x].push(y);A[y].push(x);
  }
  const vals=new Int8Array(A.length).fill(-1);
  for(let j=0;j<A.length;j++)if(A[j].length&&vals[j]===-1){
   vals[j]=0;const Q=[j];for(let h=0;h<Q.length;h++)for(const v of A[Q[h]]){
    if(vals[v]===-1){vals[v]=vals[Q[h]]^1;Q.push(v);}
    if(vals[v]===vals[Q[h]])return false;
   }
  }
  return true;
 }
 const counts=[];
 for(let k=forced.length;k<=limit;k++){
  const tried=new Set;let good=null,nCodes=0;
  function go(K){
   const sig=K.join();if(tried.has(sig)||good)return;tried.add(sig);
   if(K.length===k){
    nCodes++;
    if(check(K)&&(!erasure||K.every(t=>check(K.filter(i=>i!==t)))))good=K;
    return;
   }
   let choose=null;
   for(const row of signs){const c=row.filter(i=>K.includes(i)).length;if(c>=erasure+1)continue;const rem=row.filter(i=>!K.includes(i));
    if(c+Math.min(rem.length,k-K.length)<erasure+1)return;
    if(!choose||rem.length<choose.length)choose=rem;
   }
   for(const i of choose??avail.filter(i=>!K.includes(i)))go([...K,i].sort((a,b)=>a-b));
  }
  go(forced);counts.push(nCodes);if(good)return {forced,good,counts};
 }
 return {forced,counts};
}

function eq(a,b){if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));}
let Expected={suffix:[6,1,3,3],cap:[7,2,4,4],wheelplus:[17,4,6,8],full:[19,4,6,8],edge:[11,2,4,4]};
function xorEight(E){
 const C=Array.from({length:171},(_,i)=>E.reduce((v,x,j)=>v|(Number(x.diff.includes(i))<<j),0)), goal=(1<<E.length)-1;
 const f=[...new Set(E.filter(q=>q.diff.length===2).flatMap(q=>q.diff))].sort((a,b)=>a-b);
 eq(f,[3,4,165,166]);
 const x=C.flatMap((v,i)=>v&&!f.includes(i)?[i]:[]);
 function test(T){
  const c=new Uint32Array(20), u=new Uint32Array(20);let kernel=0;
  for(let i=0;i<T.length;i++){
   let v=C[T[i]],s=1<<i;
   while(v){const p=31-Math.clz32(v);if(!c[p]){c[p]=v;u[p]=s;break;}v^=c[p];s^=u[p];}
   if(!v)kernel|=s;
  }
  let y=goal,s=0;
  while(y){const p=31-Math.clz32(y);if(!c[p])return false;y^=c[p];s^=u[p];}
  return (s&~kernel)===0;
 }
 let ans=null, count=[];
 for(let m=0;m<=4&&!ans;m++){let ct=0;function go(i,u){if(!u){ct++;if(test(f))ans=f.slice();return;}
  for(let j=i;j+u<=x.length&&!ans;j++){f.push(x[j]);go(j+1,u-1);f.pop();}
 }go(0,m);count.push(ct);}
 return {ans,count};
}
for(const [key,E] of Object.entries(family))if(Expected[key]){
 const m=solve(E,0,false,4),a=solve(E,1,false,6),l=['wheelplus','full'].includes(key)?xorEight(E):solve(E,1,true,4);
 const ans=l.good??l.ans;
 eq([E.length,m.good.length,a.good.length,ans.length],Expected[key]);
 Out[key]={plain:m.good,nonlinear:a.good,linear:ans,counts:a.counts,linearCounts:l.count};
}
const E=family.wheelplus.filter(q=>q.diff.length===2);
eq(E.map(x=>[x.a,x.b,...x.diff]),[[4,5,165,166],[9,10,165,166],[55,57,3,4],[56,58,3,4]]);
console.log(Out);
