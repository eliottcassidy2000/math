// Exact named-erasure degree and blind-affine obstruction under predecessor transport.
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

const E=family.wheelplus, taps=Array.from({length:171},(_,i)=>i);
const X=G.map(g=>taps.map(i=>g[i/3|0]>>(i%3)&1));
const force=[3,4,165,166];
const Others=taps.filter(i=>!force.includes(i));
const F=degree=>Array.from({length:32},(_,w)=>Array.from({length:31},(_,i)=>i+1).filter(m=>m.toString(2).replaceAll('0','').length<=degree).reduce((s,m,i)=>s|(Number((w&m)===m)<<i),0));
const FF=[null,F(1),F(2),F(3),F(4),F(5)];
function fit(pts,T,d){
 const V=T.map(t=>X.map(g=>g[t])), W=X.map((_,i)=>V.reduce((z,x,j)=>z|(x[i]<<j),0)), B=new Int32Array(31), R=new Int8Array(31);
 for(const {a,b} of pts){let x=FF[d][W[a]]^FF[d][W[b]], r=1;
  while(x){const j=31-Math.clz32(x);if(!B[j]){B[j]=x;R[j]=r;break;}x^=B[j];r^=R[j];}
  if(!x&&r)return false;
 }
 return true;
}
let counts=[0,0,0,0,0,0], W=[], separators=0, exact=0;
for(let a=0;a<Others.length;a++)for(let b=a+1;b<Others.length;b++){
 const T=[...force,Others[a],Others[b]].sort((x,y)=>x-y);
 if(E.some(q=>T.filter(i=>q.diff.includes(i)).length<2))continue;separators++;
 const U=T.map(q=>T.filter(j=>j!==q));
 for(let d=1;d<=5;d++)if(U.every(V=>fit(E,V,d))){
  counts[d]++;W[d]??=T;exact++;break;
 }
}

function eq(a,b){if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));}
eq([counts,separators,exact,W[2]],[[0,0,1,0,0,0],553,1,[3,4,78,90,165,166]]);
const Q={};for(const t of W[2]){
 const T=W[2].filter(p=>p!==t), mon=Array.from({length:31},(_,i)=>i+1).filter(m=>m.toString(2).replaceAll("0","").length<=2);
 const w=X.map(g=>T.reduce((z,i,j)=>z|(g[i]<<j),0)), target=(1<<E.length)-1;
 const cols=mon.map(m=>E.reduce((z,{a,b},j)=>z|(Number(((w[a]&m)===m)!==((w[b]&m)===m))<<j),0));
 let best=null;for(let k=1;k<(1<<mon.length);k++){
  const J=mon.filter((_,i)=>k>>i&1);
  if(best&&best.length<=J.length)continue;if(cols.reduce((v,x,i)=>v^((k>>i&1)?x:0),0)===target)best=J;
 }
 if(!best)throw Error('missing quadratic');Q[t]=best.map(m=>T.filter((_,i)=>m>>i&1));
}
const ends=[...new Set(E.flatMap(({a,b})=>[a,b]))],types=new Map;
for(const t of taps){
 const key=ends.map(i=>X[i][t]).join("");if(!types.has(key))types.set(key,[]);types.get(key).push(t);
}
const rep=[...types.values()].filter(x=>x.length>=2),unhit=E.filter(e=>!rep.some(T=>e.diff.includes(T[0]))).map(({a,b})=>[a,b]);
eq([rep.length,unhit],[9,[[4,5],[9,10],[55,57],[56,58]]]);
for(const Epair of E.filter(q=>q.diff.length===2))if(rep.some(z=>Epair.diff.includes(z[0])))throw Error("repeat defect");
console.log({Q,rep,unhit});
