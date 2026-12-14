// Exact compacted blind deletion for the transported suffix decision.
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
const S0=Array.from({length:171},(_,i)=>i), E=family.wheelplus.map(q=>[q.a,q.b,q.diff]), ids=[...new Set(E.flatMap(a=>a.slice(0,2)))], index=new Map(ids.map((i,j)=>[i,j]));
const X=ids.map(i=>S0.map(t=>G[i][t/3|0]>>(t%3)&1));
const C=E.map(([a,b])=>[index.get(a),index.get(b)]), rows=E.map(x=>new Set(x[2]));
const T=[3,4,165,166], Avail=S0.filter(i=>!T.includes(i));
function check(K){
 for(const r of rows){let tally=0;for(const i of K)tally+=r.has(i);if(tally<2)return false;}
 const colors=new Int8Array(ids.length).fill(-1), decks=X.map(row=>{
   let u=0,v=0,w=0,q=0,r=0;for(const a of K)w=(w<<1)|row[a];
   for(let j=0;j<K.length;j++){const m=(1<<j)-1,c=(w&m)|((w>>(j+1))<<j);if(c<32)u|=1<<c;else if(c<64)v|=1<<(c-32);else if(c<96)q|=1<<(c-64);else r|=1<<(c-96);}
   return [u,v,q,r];
 });
 const A=Array.from({length:ids.length},()=>[]), add=(a,b,s)=>{A[a].push([b,s]);A[b].push([a,s]);};
 for(const [a,b] of C){if(decks[a].some((x,i)=>x&decks[b][i]))return false;add(a,b,1);}
 for(let a=1;a<A.length;a++)for(let b=0;b<a;b++)if(decks[a].some((x,i)=>x&decks[b][i]))add(a,b,0);
 for(let a=0;a<A.length;a++)if(colors[a]<0){colors[a]=0;const Q=[a];for(const i of Q)for(const [j,s] of A[i]){
  const v=colors[i]^s;if(colors[j]<0){colors[j]=v;Q.push(j);}else if(colors[j]!==v)return false;
 }}
 return true;
}
let counts=[],w=null;
for(let k=0;k<=3&&!w;k++){
 let count=0;function go(j,c){if(!c){count++;const s=T.slice().sort((a,b)=>a-b);if(check(s))w=s;return;}
 for(let p=j;p+c<=Avail.length&&!w;p++){T.push(Avail[p]);go(p+1,c-1);T.pop();}
 }
 go(0,k);counts.push(count);
}
const eight=check([3,4,7,75,90,134,165,166]);
if(w||!eight||counts.join()!=="1,167,13861,762355"||E.length!==17)throw Error("transported compacted erasure budget");
console.log({counts,eight});